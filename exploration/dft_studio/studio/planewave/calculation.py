"""What a run does, in the units of its script: Angstrom and eV. Every result goes to planewave.json as soon as it is known."""

import json
import math
import os
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import scipy.linalg

from .bonds import Places, Walk
from .crystal import BOHR, HARTREE, Crystal
from .forces import forces
from .pseudo import Pseudo
from .reduced import Reduced, Wedge, rim
from .scf import FULL, INSULATOR, Momentum, ground_state, guess, localisation, lowest

BIN = 0.01  # eV: steps of the density of states
PARTS = 6  # each cell of the mesh is divided this often along every direction for the density of states
STENCIL = 0.004  # 1/Angstrom: distance of the momenta that give the masses
SAME = 1e-4  # singular values below this are not a new direction of the basis


class Calculation:
    """One material with one set of settings.

    cell: rows, Angstrom. atoms: [(element, x, y, z)] in fractions of it. pseudos: {element: file}. cutoff, smearing: eV. kpts: grid of momenta.
    accuracy: electrostatic energy of the last change of the density, eV per cell. cores: processors to use."""

    def __init__(self, cell, atoms, pseudos, functional, cutoff, kpts, smearing=0.0, accuracy=1e-7, cores=1):
        self.cell, self.symbols = np.array(cell, float), [a[0] for a in atoms]
        self.places = np.array([a[1:4] for a in atoms], float)
        files = {e: Pseudo(f) for e, f in pseudos.items()}
        for e, p in files.items():
            if p.spin_orbit:
                raise ValueError(
                    f'The file of {e} is made for spin-orbit coupling, which this program does not have'
                )
        self.kinds = [files[e] for e in self.symbols]
        self.functional, self.cutoff, self.kpts = functional, cutoff / HARTREE, tuple(kpts)
        self.smearing, self.accuracy = smearing / HARTREE, accuracy / HARTREE
        self.electrons = sum(p.z for p in self.kinds)
        self.filled = math.ceil(self.electrons / 2 - 1e-9)
        self.odd = abs(self.electrons / 2 - self.filled) > 1e-9
        self.metal = self.odd  # what the last cycle found; a gap is what is tried first
        self.cores = cores
        self.each = ThreadPoolExecutor(cores).map if cores > 1 else map
        self.started, self.results, self.cycles, self.before = time.time(), {}, 0, None
        self.save(electrons=self.electrons)

    # ---- files that Studio reads while the program runs
    def save(self, **parts):
        self.results.update(parts)
        self._write('planewave.json', self.results)

    def progress(self, done, total, label):
        self._write('progress.json', {'done': done, 'total': total, 'label': label, 'time': time.time()})
        self.say(f'{done}/{total} {label}')

    def say(self, text):
        print(f'[{time.time() - self.started:7.1f} s] {text}', flush=True)

    @staticmethod
    def _write(name, content):
        with open(name + '.tmp', 'w', encoding='utf-8') as f:
            json.dump(content, f)
        os.replace(name + '.tmp', name)

    # ---- the ground state
    def crystal(self, cell=None, places=None, cutoff=None, like=True):
        return Crystal(
            np.array(self.cell if cell is None else cell) / BOHR,
            self.places if places is None else places,
            self.kinds,
            cutoff or self.cutoff,
            symmetry=like,
        )

    def solve(self, crystal, kpts=None):
        """The self-consistent cycle. Without a gap the occupations are smeared; with one, only the filled bands are computed. Which of the two it is
        is decided anew every time, because a gap can open or close when atoms move or the cell changes; the last answer is what is tried first. Every
        cycle starts from the density and the states of the one before."""
        self.cycles += 1
        self.say(f'cycle {self.cycles}, goal {self.accuracy * HARTREE:.2e} eV')

        def log(step, energy, change, products):
            self.say(f'step {step:3d}  energy {energy * HARTREE:.6f} eV  change {change * HARTREE:.2e} eV')

        def cycle(before, last, **more):
            r = ground_state(
                crystal,
                kpts or self.kpts,
                functional=self.functional,
                tol=self.accuracy,
                log=log,
                before=before,
                each=self.each,
                **more,
            )
            self.say('converged' if r['converged'] else 'not converged')
            if last and not r['converged']:
                raise RuntimeError(f'convergence NOT achieved after {r["steps"]} steps')
            return r

        least = max(INSULATOR * self.smearing, 1e-3)
        if not self.metal:
            r = cycle(self.before, last=not self.smearing)
            if r['converged']:
                gap = self._gap(r, 5e-3)
                self.metal = gap < least
                self.say(
                    f'gap on the grid {gap * HARTREE:.3f} eV: '
                    + ('the occupations need a smearing' if self.metal else 'an insulator')
                )
                self._keep(r)
                if not self.metal:
                    return r
            if not self.smearing:
                raise ValueError('This material has no gap. It needs a smearing.')
        n = self.filled
        more = {'smearing': 'cold', 'bands': max(n + 4, int(1.2 * n))}
        r = cycle(self.before, last=False, width=self.smearing, **more)
        if not r[
            'converged'
        ]:  # a level that flips between full and empty. A wide smearing holds it still; from there it is a small step back
            self.say(f'once more by way of a smearing of {10 * self.smearing * HARTREE:g} eV')
            r = cycle(None, last=True, width=10 * self.smearing, **more)
            r = cycle(r, last=True, width=self.smearing, **more)
        self._keep(r)
        self.metal = self.odd or r['bands'][:, n].min() - r['bands'][:, n - 1].max() < least
        return r

    def _keep(self, r):
        """What the next cycle starts from. The projectors in r take ten times as much memory."""
        self.before = {name: r[name] for name in ('crystal', 'density', 'k', 'waves', 'states')}

    def _gap(self, r, tol=1e-3):
        """From the highest filled to the lowest empty state on the grid (Hartree). tol: residual of the empty states."""

        def empty(p, x):
            p.set(r['V'])
            start = np.hstack([x, guess(p, self.filled + 1)]) if len(p.m) > FULL else None
            e = lowest(p, self.filled + 1, start, tol)[0]
            p.forget()
            return e[-1]

        return min(self.each(empty, r['points'], r['states'])) - r['bands'][:, self.filled - 1].max()

    def ground_state(self, with_forces=True):
        """Total energy, energies of the states on the grid, and forces."""
        c = self.crystal()
        r = self.solve(c)
        self.save(
            energy_eV=r['energy'] * HARTREE,
            metal=bool(self.metal),
            fermi=r['fermi'] * HARTREE,
            kpts=r['k'].tolist(),
            eigenvalues=(r['bands'] * HARTREE).tolist(),
        )
        if with_forces:
            self.save(forces=(forces(c, r) * HARTREE / BOHR).tolist())
        return c, r

    def density(self, c, r):
        """density.npz: valence density n, electron localisation, and the densities r_X, n_X of the free atoms that the pseudopotentials describe."""
        back = np.exp(
            2j * np.pi * c.m @ c.moved
        )  # the crystal had been moved to have its inversion centre in the origin
        n, elf = c.real(r['density'] * back), c.real(c.waves(localisation(r)) * back)
        found = {'n': n / BOHR**3, 'elf': np.clip(elf, 0, 1)}
        for e, p in zip(self.symbols, self.kinds):
            use = p.r > 1e-3
            found['r_' + e] = p.r[use] * BOHR
            found['n_' + e] = p.rho[use] / (4 * np.pi * found['r_' + e] ** 2 * BOHR)
        np.savez_compressed('density.npz', **{k: v.astype(np.float32) for k, v in found.items()})

    def relax(self, largest_force, steps=60):
        """Moves the atoms until no force is larger than largest_force (eV/Angstrom). The steps start from the stiffness of the bonds (bonds.py)."""
        frames, atoms = [], Places(self.symbols, self.places @ self.cell, self.cell)
        walk = Walk(atoms)
        for step in range(steps + 1):
            x = atoms.positions
            c = self.crystal(places=x @ np.linalg.inv(self.cell))
            r = self.solve(c)
            F = forces(c, r) * HARTREE / BOHR
            top = float(np.linalg.norm(F, axis=1).max())
            frames.append(
                {
                    'cell': self.cell.tolist(),
                    'pos': (x @ np.linalg.inv(self.cell)).tolist(),
                    'e': r['energy'] * HARTREE,
                    'fmax': top,
                }
            )
            self.save(
                frames=frames,
                energy_eV=frames[-1]['e'],
                forces=F.tolist(),
                metal=bool(self.metal),
                fermi=r['fermi'] * HARTREE,
                kpts=r['k'].tolist(),
                eigenvalues=(r['bands'] * HARTREE).tolist(),
                relaxed=top < largest_force,
            )
            self.progress(step, steps, f'relaxation step {step}: largest force {top:.3f} eV/A')
            if top < largest_force or step == steps:
                return
            walk.next(x, F)

    def equation_of_state(self, scales):
        """Total energy against the volume. scales: factors on the lattice constants."""
        V, E = [], []
        for i, s in enumerate(scales):
            self.progress(i, len(scales), f'volume {i + 1} of {len(scales)}')
            E.append(self.solve(self.crystal(self.cell * s))['energy'] * HARTREE)
            V.append(abs(np.linalg.det(self.cell * s)))
            self.save(volumes=V, energies=E)

    def converge(self, cutoffs, grids):
        """Total energy and gap against the cutoff (eV) and the grid of momenta."""
        out, total = {'ecut': [], 'kpts': []}, len(cutoffs) + len(grids)
        for name, values in (('ecut', cutoffs), ('kpts', grids)):
            for v in values:
                done = len(out['ecut']) + len(out['kpts'])
                self.progress(
                    done, total, f'cutoff {v} eV' if name == 'ecut' else f'grid {" x ".join(map(str, v))}'
                )
                c = self.crystal(cutoff=v / HARTREE if name == 'ecut' else None)
                r = self.solve(c, kpts=None if name == 'ecut' else tuple(v))
                gap = 0.0 if self.metal else self._gap(r) * HARTREE
                out[name].append([v, r['energy'] * HARTREE / len(self.symbols), max(gap, 0.0), len(r['k'])])
                self.save(converge=out)

    # ---- the bands everywhere, from the reduced basis
    def bands(self, path, empty=8, spacing=0.06, dos=True, masses=True, density=False):
        """The ground state, then energies on the path (fractions), on a mesh through the whole zone (spacing: 1/Angstrom) and around the edges.
        density: also keep where the electrons are."""
        n = 4
        self.progress(0, n, 'Self-consistent ground state')
        c, r = self.ground_state(with_forces=False)
        if density:
            self.density(c, r)
        self.progress(1, n, 'Exact solutions for the reduced basis')
        b = Reduced(c, r['V'], self.filled + empty, log=self.say, each=self.each, cores=self.cores)
        self.save(
            basis={
                'momenta': len(b.chosen),
                'functions': b.basis.shape[1],
                'waves': len(b.m),
                'error_meV': b.error * HARTREE * 1000,
            }
        )
        self.progress(2, n, 'Bands on the path')
        self.save(path=(b.solve(path) * HARTREE).tolist())
        size = np.maximum(np.ceil(np.linalg.norm(c.reciprocal, axis=1) / BOHR / spacing).astype(int), 1)
        k, w = c.kpoints(size)
        self.progress(3, n, f'Bands on a mesh of {" x ".join(map(str, size))}: {len(k)} momenta')
        parts = np.array_split(k, max(1, min(self.cores, len(k) // 64)))
        found = list(self.each(lambda q: b.solve(q, slopes=True), parts))
        E, v = (np.concatenate([x[i] for x in found]) for i in (0, 1))
        if not self.metal and E[:, self.filled - 1].max() >= E[:, self.filled].min():
            self.metal = True
            self.say('the bands overlap between the momenta of the grid: a metal')
            self.save(metal=True)
        self.save(
            mesh={
                'grid': size.tolist(),
                'k': np.round(k, 6).tolist(),
                'e': np.round(E * HARTREE, 5).tolist(),
            }
        )
        if not self.metal:
            self._edges(b, k, E, size, masses)
        if dos:
            self._density_of_states(c, size, w, E, v)

    def _density_of_states(self, c, size, w, E, v):
        """Inside each cell of the mesh the bands go on linearly with their slopes, so the mesh can be coarse compared with the steps of the curve.
        The cell is the one with the full symmetry (Wigner and Seitz), because the slopes belong to one of several equivalent momenta."""
        cell = c.reciprocal / size[:, None]
        t = (np.arange(PARTS) + 0.5) / PARTS - 0.5
        inside = np.stack(np.meshgrid(t, t, t, indexing='ij'), -1).reshape(-1, 1, 3)
        near = np.stack(np.meshgrid(*[(-1, 0, 1)] * 3, indexing='ij'), -1).reshape(1, -1, 3)
        images = (inside + near) @ cell
        inside = images[np.arange(len(images)), (images**2).sum(axis=-1).argmin(axis=1)]
        low, high = E.min() * HARTREE - 1, E[:, -1].min() * HARTREE  # above that, bands are missing
        edges, weights = np.arange(low, high, BIN), np.broadcast_to(w[:, None], E.shape)
        least, most = np.full(E.shape[1], -np.inf), np.full(E.shape[1], np.inf)
        if not self.metal:  # no state lies in the gap, whatever the slope says
            most[: self.filled], least[self.filled :] = (
                self.results['edges']['vbm'],
                self.results['edges']['cbm'],
            )

        def states(d):
            return np.histogram(np.clip((E + v @ d) * HARTREE, least, most), bins=edges, weights=weights)[0]

        count = sum(self.each(states, inside))
        count = count * 2 / len(inside) / BIN  # states per eV, both spins
        out = {
            'e': np.round((edges[1:] + edges[:-1]) / 2, 5).tolist(),
            'total': np.round(count, 5).tolist(),
            'mesh': size.tolist(),
            'momenta': len(E),
        }
        if self.metal:  # the level up to which this curve holds all electrons
            i = int(np.searchsorted(filled := np.cumsum(count) * BIN, self.electrons))
            out['fermi'] = float(
                edges[i] + BIN * (self.electrons - (filled[i - 1] if i else 0)) / max(count[i] * BIN, 1e-12)
            )
        self.save(dos=out)

    def _edges(self, b, k, E, size, masses):
        """The top of the filled and the bottom of the empty bands in the whole zone, and the smallest direct gap: from the best momenta of the mesh in
        ever smaller steps."""
        n = self.filled
        look = {
            'vbm': lambda e: -e[:, n - 1],
            'cbm': lambda e: e[:, n],
            'direct': lambda e: e[:, n] - e[:, n - 1],
        }
        steps = np.stack(np.meshgrid(*[(-1, 0, 1)] * 3, indexing='ij'), -1).reshape(-1, 3)
        out, known = {}, {}

        def bands_at(q):
            """Each momentum once: symmetry makes most of the 27 around a corner of the zone equal, and the searches cross each other."""
            names = [tuple(x) for x in np.round(b.wedge(q), 9) + 0.0]
            new = [x for x in dict.fromkeys(names) if x not in known]
            if new:
                known.update(zip(new, b.solve(np.array(new), fold=False)))
            return np.array([known[x] for x in names])

        for name, height in look.items():
            best = (np.inf, None)
            for i in np.argsort(height(E), kind='stable')[:3]:
                x, h, step = k[i], height(E[i : i + 1])[0], 0.5 / size
                while step.max() > 2e-5:
                    y = height(bands_at(x + steps * step))
                    j = int(y.argmin())
                    if y[j] < h - 1e-9:
                        x, h = x + steps[j] * step, y[j]
                    else:
                        step = step / 2
                if h < best[0] - 1e-8:
                    best = h, x
            out[name] = best
        gap = {
            'vbm': -out['vbm'][0] * HARTREE,
            'cbm': out['cbm'][0] * HARTREE,
            'direct_gap': out['direct'][0] * HARTREE,
        }
        for x in out:
            gap['k_' + x] = np.round(out[x][1] - np.rint(out[x][1]), 5).tolist()
        self.save(edges=gap)
        if not masses:
            return
        X, Y, Z = np.eye(3)
        ways = [X, Y, Z, X + Y, X + Z, Y + Z]
        offsets = np.array([0 * X] + [s * d for d in ways for s in (1, -1)]) * STENCIL * BOHR
        stencil = {'h': STENCIL, 'order': 'centre, then +/- x, y, z, xy, xz, yz'}
        for edge in ('vbm', 'cbm'):
            x, turn = b.wedge(out[edge][1], turns=True)
            around = x + offsets @ np.linalg.inv(b.crystal.reciprocal) @ turn[0]
            e = b.solve(around, common=True, fold=False) * HARTREE
            stencil[edge] = (e[:, max(0, n - 6) : n] if edge == 'vbm' else e[:, n : n + 4]).tolist()
        self.save(mass_stencil=stencil)

    # ---- the bands while the crystal changes its shape
    def film(self, pattern, reach, path, empty=6, nodes=5, frames=41):
        """The bands while the crystal is squeezed and stretched.

        pattern: 3 x 3 matrix; the cell becomes cell (1 + s pattern). reach: largest |s|. The ground state is computed at a few strains (nodes). In a
        basis that holds the states of all of them, the Hamiltonian at any strain between is a polynomial through the ones at the nodes. One more
        full calculation, where that polynomial is weakest, measures the error."""
        if self.odd:
            self.say('no film: an odd number of electrons leaves no gap to follow')
            return
        pattern, path = np.array(pattern, float), np.array(path, float)
        s = -reach * np.cos(np.pi * (np.arange(nodes) + 0.5) / nodes) / np.cos(np.pi / 2 / nodes)
        total, n = nodes + 3, self.filled + empty
        cells = [self.cell @ (np.eye(3) + x * pattern) for x in s]
        lender = self.crystal(cells[-1])  # any strain but 0: the symmetry that all of them have
        self.progress(0, total, 'Preparing')
        wedge = Wedge(lender)
        size = np.maximum(self.kpts, 6)
        grid = np.stack(np.meshgrid(*[np.arange(x) / x for x in size], indexing='ij'), -1).reshape(-1, 3)
        edges = self.results.get('edges') or {}  # where bands() found them
        edges = [edges[x] for x in ('k_vbm', 'k_cbm', 'k_direct') if x in edges]
        points = np.vstack([path, *edges, np.unique(np.round(wedge(grid), 9), axis=0)])
        crystals = [self.crystal(x, like=lender) for x in cells]
        waves = set()
        for c in crystals:
            for k in points:
                waves |= {
                    tuple(x)
                    for x in c.m[(((c.m + k) @ c.reciprocal) ** 2).sum(axis=1) <= 2 * c.cutoff].tolist()
                }
        waves = np.array(sorted(waves))
        basis, parts, energies = None, [], []
        for i in sorted(range(nodes), key=lambda i: abs(s[i])):
            self.progress(len(parts), total, f'Ground state and basis at {s[i] * 100:+.1f} %')
            r = self.solve(crystals[i])
            energies.append((float(s[i]), r['energy'] * HARTREE))
            b = Reduced(
                crystals[i],
                r['V'],
                n,
                points=points,
                waves=waves,
                start=basis,
                log=self.say,
                each=self.each,
                cores=self.cores,
            )
            basis = b.basis
            parts.append((s[i], b))
        parts.sort(key=lambda x: x[0])
        self.progress(
            nodes,
            total,
            f'The Hamiltonian at {len(points)} momenta and {nodes} strains: {basis.shape[1]} functions',
        )
        small = np.array(
            [b.matrices(points, basis, self.each) for _, b in parts]
        )  # [node, momentum, function, function]
        outer = parts[0][1].outer
        for _, b in parts:
            outer = outer | b.outer
        thin, waves = basis[outer], parts[0][1].m[outer]
        more = min(n + 2, basis.shape[1])

        def bands(x, some):
            """[momentum, band] at the strain x (eV)."""
            weight = [np.prod([(x - q) / (p - q) for q in s if q != p]) for p in s]
            back = 2 * np.pi * np.linalg.inv(self.cell @ (np.eye(3) + x * pattern) / BOHR).T

            def one(i):
                H = sum(a * h for a, h in zip(weight, small[:, i]))
                e, y = scipy.linalg.eigh(H, subset_by_index=(0, more - 1), driver='evr', check_finite=False)
                kinetic = (((waves + points[i]) @ back) ** 2).sum(axis=1) / 2
                return rim(thin, kinetic, self.cutoff, e, y)[:n]

            return np.array(list(self.each(one, some))) * HARTREE

        every, v = np.arange(len(points)), self.filled
        out = {x: [] for x in ('s', 'bands', 'gap', 'direct', 'top', 'k_top', 'k_bottom')}
        self.progress(nodes + 1, total, f'Bands at {frames} strains')
        for x in np.linspace(-reach, reach, frames):
            e = bands(x, every)
            top, bottom = e[:, v - 1], e[:, v]
            out['s'].append(float(x))
            out['bands'].append(np.round(e[: len(path)] - top.max(), 4).tolist())
            out['gap'].append(float(bottom.min() - top.max()))
            out['direct'].append(float((bottom - top).min()))
            out['top'].append(float(top.max()))
            out['k_top'].append(np.round(points[top.argmax()], 5).tolist())
            out['k_bottom'].append(np.round(points[bottom.argmin()], 5).tolist())
        out.update(
            pattern=pattern.tolist(),
            energies=sorted(energies),
            functions=basis.shape[1],
            waves=len(basis),
            momenta=len(points),
        )
        self.save(film=out)
        x = float((s[-1] + s[-2]) / 2)
        self.progress(nodes + 2, total, f'A full calculation at {x * 100:+.1f} % as a test')
        c = self.crystal(self.cell @ (np.eye(3) + x * pattern), like=lender)
        r = self.solve(c)
        some = np.unique(np.linspace(0, len(points) - 1, 8).astype(int))

        def exact(i):
            p = Momentum(c, points[i])
            p.set(r['V'])
            return lowest(p, n, None, 1e-5)[0] * HARTREE

        true, mine = np.array(list(self.each(exact, some))), bands(x, some)
        keep = min(v + 4, n)
        shift = (true - mine)[:, :v].mean()
        out['test'] = {
            'strain': x,
            'momenta': len(some),
            'error_meV': float(np.abs(true - mine - shift)[:, :keep].max() * 1000),
            'shift_meV': float(shift * 1000),
            'energy_eV': r['energy'] * HARTREE,
        }
        self.save(film=out)
