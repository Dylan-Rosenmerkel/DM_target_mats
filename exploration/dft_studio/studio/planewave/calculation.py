"""What a run does, in the units of its script: Angstrom and eV. Every result goes to planewave.json as soon as it is known."""

import json
import math
import os
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from . import functionals
from .bonds import Flexible, Places, Walk
from .crystal import BOHR, HARTREE, Crystal
from .dispersion import attraction
from .exchange import ground_state_with_exchange, states_at
from .forces import forces
from .lapack import lowest_eigenpairs
from .products import GOAL
from .pseudo import Pseudo
from .reduced import Reduced, Wedge, rim
from .scf import FULL, INSULATOR, START, Momentum, ground_state, guess, localisation, lowest
from .stress import VOIGT, missing, stress

BIN = 0.01  # eV: steps of the density of states
PARTS = 6  # each cell of the mesh is divided this often along every direction for the density of states
HEAD_START = 1e-5  # Hartree: how well the cycle without spin-orbit coupling is converged that the one with it starts from
SLIT = 4e-4  # Hartree: a smaller gap on the mesh (10 meV) can close between its momenta
STENCIL = 0.004  # 1/Angstrom: distance of the momenta that give the masses
GPA = 160.2176634  # one eV/Angstrom^3
REST = 0.05  # GPa: stress that may be left in a relaxed cell. In a small cell the limit on the forces alone allows more
UNEVEN = 1.5  # the exchange lowers no empty state by more than this multiple of what it does to others
MISS = 1e-3 / HARTREE  # error of the bands by the exact exchange above which it is computed once more, better
SAME = 1e-4  # singular values below this are not a new direction of the basis


class Calculation:
    """One material with one set of settings.

    cell: rows, Angstrom. atoms: [(element, x, y, z)] in fractions of it. pseudos: {element: file}. cutoff, smearing: eV. kpts: grid of momenta.
    functional: a name in functionals.FUNCTIONALS or parts of libxc, 'GGA_X_WC+GGA_C_PBE'. accuracy: electrostatic energy of the last change of the
    density, eV per cell. cores: processors to use. spin_orbit: with spin-orbit coupling; the files of the heavy atoms must then be fully
    relativistic. dispersion: ('d3bj' or 'd3zero', functional that it corrects) adds the attraction between distant atoms. hubbard: {element: (shell
    such as '3d', U in eV)}, see hubbard.py."""

    def __init__(
        self,
        cell,
        atoms,
        pseudos,
        functional,
        cutoff,
        kpts,
        smearing=0.0,
        accuracy=1e-7,
        cores=1,
        spin_orbit=False,
        dispersion=None,
        hubbard=None,
    ):
        self.cell, self.symbols = np.array(cell, float), [a[0] for a in atoms]
        self.places = np.array([a[1:4] for a in atoms], float)
        files = {e: Pseudo(f) for e, f in pseudos.items()}
        self.spin_orbit = spin_orbit
        if spin_orbit and not any(p.spin_orbit for p in files.values()):
            raise ValueError(
                'Spin-orbit coupling needs fully relativistic pseudopotentials, and none of these is one.'
            )
        self.kinds = [files[e] for e in self.symbols]
        self.functional, self.cutoff = functionals.functional(functional), cutoff / HARTREE
        self.kpts = tuple(kpts)
        self.hybrid = self.functional.share is not None  # with exact exchange
        self.smearing, self.accuracy, self.dispersion = smearing / HARTREE, accuracy / HARTREE, dispersion
        self.hubbard = {e: (shell, U / HARTREE) for e, (shell, U) in (hubbard or {}).items() if U}
        self.electrons = sum(p.z for p in self.kinds)
        self.holds = 1 if spin_orbit else 2  # electrons in a state
        self.filled = math.ceil(self.electrons / self.holds - 1e-9)
        # without a magnetic moment states come in pairs, so that an odd number of electrons always leaves one half full
        self.odd = abs(self.electrons / 2 - round(self.electrons / 2)) > 1e-9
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
    def crystal(self, cell=None, places=None, cutoff=None, like=True, spinor=None):
        return Crystal(
            np.array(self.cell if cell is None else cell) / BOHR,
            self.places if places is None else places,
            self.kinds,
            cutoff or self.cutoff,
            symmetry=like,
            spinor=self.spin_orbit if spinor is None else spinor,
            U=self.hubbard,
        )

    def solve(self, crystal, kpts=None):
        """The self-consistent cycle. Without a gap the occupations are smeared; with one, only the filled bands are computed. Which of the two it is
        is decided anew every time, because a gap can open or close when atoms move or the cell changes; the last answer is what is tried first. Every
        cycle starts from the density and the states of the one before. The first one with spin-orbit coupling starts from one without it, which costs
        a small part of the time and leaves little to do."""
        if crystal.spinor and self.before is None:
            c = crystal
            plain = Crystal(c.cell, c.places - c.moved, c.kinds, c.cutoff, symmetry=c, U=c.U)
            self.say('first without spin-orbit coupling')
            self._solve(plain, kpts, max(self.accuracy, HEAD_START))
        return self._solve(crystal, kpts, self.accuracy)

    def _solve(self, crystal, kpts, accuracy):
        self.cycles += 1
        self.say(f'cycle {self.cycles}, goal {accuracy * HARTREE:.2e} eV')
        n, spare = (
            math.ceil(self.electrons / crystal.holds - 1e-9),
            8 // crystal.holds,
        )  # filled states, empty ones for a metal

        pull = self.attraction(crystal) if self.dispersion else (0.0, 0.0)

        def log(step, energy, change, products):
            self.say(f'step {step:3d}  energy {energy * HARTREE:.6f} eV  change {change * HARTREE:.2e} eV')

        def cycle(before, last, **more):
            if self.hybrid:
                more['tell'] = self.say
            r = (ground_state_with_exchange if self.hybrid else ground_state)(
                crystal,
                kpts or self.kpts,
                functional=self.functional,
                tol=accuracy,
                log=log,
                before=before,
                each=self.each,
                pull=pull,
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
                gap = self._gap(r, 5e-3, least)
                self.metal = gap < least
                self.say(
                    f'gap on the grid {"at most " if self.hybrid else ""}{gap * HARTREE:.3f} eV: '
                    + ('the occupations need a smearing' if self.metal else 'an insulator')
                )
                self._keep(r)
                if not self.metal:
                    return r
            if not self.smearing:
                raise ValueError('This material has no gap. It needs a smearing.')
        more = {'smearing': 'cold', 'bands': max(n + spare, int(1.2 * n))}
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

    def attraction(self, crystal):
        """Energy and forces of the attraction between distant atoms."""
        return attraction(*self.dispersion, crystal, self.symbols)

    def _keep(self, r):
        """What the next cycle starts from. The projectors in r take ten times as much memory."""
        self.before = {name: r[name] for name in START}

    def _gap(self, r, tol=1e-3, enough=np.inf):
        """From the highest filled to the lowest empty state on the grid (Hartree). tol: residual of the empty states. With exact exchange the search ends
        when the gap is certain to be larger than `enough`, and the answer is only the gap to the empty states that were looked at."""
        filled = math.ceil(self.electrons / r['crystal'].holds - 1e-9)
        top = r['bands'][:, filled - 1].max()
        count = filled + 2 // r['crystal'].holds  # with spin-orbit coupling two states often have one energy

        def starts(p, x):
            return np.hstack([x, guess(p, count)]) if p.dimension > FULL else None

        def empty(p, x, F):
            p.set(r['V'], r['W'], F, r['U'])
            e = lowest(p, count, starts(p, x), tol)[0]
            p.forget()
            return e[filled]

        fock = r['fock'] or [None] * len(r['points'])
        level = np.array(list(self.each(empty, r['points'], r['starts'], fock)))
        if self.hybrid:
            # That was in the exchange between the filled states alone. The rest of it lowers the empty ones, by about as much at every momentum
            best, shift = np.inf, None
            for i in np.argsort(level):
                metal = best < top + enough < np.inf
                if metal or (shift is not None and level[i] - UNEVEN * shift > min(best, top + enough)):
                    break
                p, F = r['points'][i], fock[i]
                p.set(r['V'], r['W'], F, r['U'])
                known = r['states'][i][:, :filled], F
                found = states_at(r['exchange'], p, count, starts(p, r['starts'][i]), tol, known=known)[0]
                p.forget()
                best = min(best, found[filled])
                shift = max(shift or 0, level[i] - found[filled])
            level = best
        return np.min(level) - top

    def _alone(self, *work):
        """Like self.each, for work that may contain an exact exchange. That one shares itself out among the workers, and a worker that waited for
        other workers would wait for ever."""
        return (map if self.hybrid else self.each)(*work)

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

    def stress(self, c, r):
        """(stress, the part of it that the finite cutoff would hide), eV/Angstrom^3, positive when the cell wants to shrink. With that part the cell is
        at rest where its energy at this cutoff is lowest."""
        more = missing(c, r, self.each)
        more_energies = [lambda x: self.attraction(x)[0]] if self.dispersion else []
        if self.hybrid:
            weights = r['weights'][:, None] * r['occupations']
            more_energies.append(r['exchange'].held(r['points'], r['states'], weights))
        unit = HARTREE / BOHR**3
        return (stress(c, r, more_energies, self.each) + more) * unit, more * unit

    def relax(self, largest_force, steps=60, cell=False, empty=()):
        """Moves the atoms until no force is larger than largest_force (eV/Angstrom). The steps start from the stiffness of the bonds (bonds.py).
        cell: the cell moves too, until the stress is below REST as well, but not along its rows in `empty`, where empty space surrounds a layer or a chain."""
        start = self.symbols, self.places @ self.cell, self.cell
        atoms = Flexible(*start, empty) if cell else Places(*start)
        walk = Walk(atoms, atoms.put, atoms.length) if cell else Walk(atoms)
        frames = []
        for step in range(steps + 1):
            places = atoms.positions @ np.linalg.inv(atoms.cell)
            c = self.crystal(atoms.cell, places)
            r = self.solve(c)
            F = forces(c, r) * HARTREE / BOHR
            x, all_forces, more = atoms.positions, F, {}
            if cell:
                S, hidden = self.stress(c, r)
                x, all_forces = atoms.coordinates(), atoms.forces(F, S)
                more = {'pressure_GPa': -np.trace(S) / 3 * GPA}
                self.save(stress_GPa=(S * GPA).tolist(), basis_stress_GPa=(hidden * GPA).tolist())
            top = float(np.linalg.norm(all_forces, axis=1).max())
            rest = top < largest_force and (
                not cell or np.abs(atoms.inside @ S @ atoms.inside).max() * GPA < REST
            )
            frames.append(
                {
                    'cell': atoms.cell.tolist(),
                    'pos': places.tolist(),
                    'e': r['energy'] * HARTREE,
                    'fmax': top,
                    **more,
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
                relaxed=bool(rest),
            )
            self.progress(step, steps, f'relaxation step {step}: largest force {top:.3f} eV/A')
            if rest or step == steps:
                return
            walk.next(x, all_forces)

    def _at_rest(self, cell, places, largest_force, steps=20):
        """Moves the atoms in a cell that stays as it is: (crystal, its ground state, places, whether they are at rest)."""
        atoms = Places(self.symbols, places @ cell, cell)
        walk = Walk(atoms)
        for step in range(steps + 1):
            places = atoms.positions @ np.linalg.inv(cell)
            c = self.crystal(cell, places)
            r = self.solve(c)
            F = forces(c, r) * HARTREE / BOHR
            rest = bool(np.linalg.norm(F, axis=1).max() < largest_force)
            if rest or step == steps:
                break
            walk.next(atoms.positions, F)
        return c, r, places, rest

    def elastic(self, strains, amplitude, largest_force):
        """The stress in a cell that is strained a little up and down in each of the ways `strains`, numbers in the order xx yy zz yz xz xy. The atoms
        follow the strain until no force is larger than largest_force (eV/Angstrom). The stiffness is the slope of the stress."""
        found, relaxed = {}, True
        for i, way in enumerate(strains):
            a, b = VOIGT[way]
            places = self.places
            for j, sign in enumerate((1, -1)):
                self.progress(
                    2 * i + j, 2 * len(strains), f'strain {"xyz"[a]}{"xyz"[b]} {sign * amplitude:+.3f}'
                )
                e = np.zeros((3, 3))
                e[a, b] += sign * amplitude / 2
                e[b, a] += (
                    sign * amplitude / 2
                )  # a stretch by the amplitude, or a shear of the usual (engineering) size
                # the second time the atoms start where they went before, seen in a mirror: they follow a small strain in proportion
                c, r, places, rest = self._at_rest(
                    self.cell @ (np.eye(3) + e), 2 * self.places - places, largest_force
                )
                relaxed &= rest
                S = self.stress(c, r)[0] * GPA
                found[f'{way}{"+" if sign > 0 else "-"}'] = [S[m, n] for m, n in VOIGT]
                self.save(elastic=found, relaxed=relaxed, metal=bool(self.metal))

    def displacements(self, moves):
        """The forces (eV/Angstrom) on all atoms when one of them has moved. moves: [(number of the atom, (x, y, z) in Angstrom)]."""
        found = []
        for i, (atom, by) in enumerate(moves):
            self.progress(i, len(moves), f'displacement {i + 1} of {len(moves)} ({len(self.symbols)} atoms)')
            places = self.places.copy()
            places[atom] += np.array(by) @ np.linalg.inv(self.cell)
            c = self.crystal(places=places)
            r = self.solve(c)
            found.append((forces(c, r) * HARTREE / BOHR).tolist())
            self.save(phonon_forces=found, metal=bool(self.metal))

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
    def bands(self, path, empty=8, spacing=0.06, dos=True, masses=True, density=False, compare=False):
        """The ground state, then energies on the path (fractions), on a mesh through the whole zone (spacing: 1/Angstrom) and around the edges.
        density: also keep where the electrons are. compare: with spin-orbit coupling, also the bands on the path without it."""
        n = 4
        if compare and self.spin_orbit:
            self.progress(0, n, 'Without spin-orbit coupling')
            self._without(path, (empty + 1) // 2, spacing)
        self.progress(0, n, 'Self-consistent ground state')
        c, r = self.ground_state(with_forces=False)
        if density:
            self.density(c, r)
        self.progress(1, n, 'Exact solutions for the reduced basis')
        b = self._basis(c, r, self.filled + empty)
        if self.hybrid:
            self._exchange(b, r)
        self.save(
            basis={
                'momenta': len(b.chosen),
                'functions': b.basis.shape[1],
                'waves': len(b.m),
                'error_meV': (b.error + b.fock_miss) * HARTREE * 1000,
            }
        )
        self.progress(2, n, 'Bands on the path')
        self.save(path=self._along(b, path))
        size, k, w, E, v = self._mesh(b, spacing, lambda text: self.progress(3, n, text))
        if not self.metal and E[:, self.filled - 1].max() >= E[:, self.filled].min():
            self.metal = True
            self.say('the bands overlap between the momenta of the grid: a metal')
            self.save(metal=True)
        elif self.metal and not self.odd and E[:, self.filled].min() - E[:, self.filled - 1].max() > SLIT:
            self.metal = False
            self.say('the occupations were smeared, but there is a gap: a semiconductor')
            self.save(metal=False)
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

    def _basis(self, c, r, bands, **more):
        """The Hamiltonian of a ground state in a basis of its own states, for all momenta, but without the exact exchange."""
        if self.hybrid:
            more['seeds'] = r['exchange'].inside(Wedge(c), r['points'], r['states'])
        return Reduced(
            c, r['V'], bands, r['W'], r['U'], log=self.say, each=self.each, cores=self.cores, **more
        )

    def _exchange(self, b, r):
        """Adds the exact exchange to it. Its energies are known for the filled states at the momenta of the grid and show the error."""
        states = r['exchange'].inside(b.wedge, r['points'], r['states'])
        true = [-(np.abs(F.conj().T @ x) ** 2).sum(axis=0) for F, x in zip(r['fock'], r['states'])]
        filled = r['occupations'] > 0.01
        for goal in (GOAL, GOAL / 10):
            b.exchange(r['exchange'], goal=goal)
            found = [b.exchange_of(b.wedge(p.k)[0], *x) for p, x in zip(r['points'], states)]
            b.fock_miss = float(np.abs(np.array(found) - true)[filled].max())
            if b.fock_miss < MISS:
                break
        self.say(f'exact exchange for all momenta, error {b.fock_miss * HARTREE * 1e3:.2f} meV')

    def _along(self, b, path):
        """Bands on the path, eV."""
        parts = np.array_split(np.array(path), max(1, min(self.cores, len(path) // 8)))
        return (np.concatenate(list(self.each(b.solve, parts))) * HARTREE).tolist()

    def _mesh(self, b, spacing, tell):
        """Energies and slopes of the bands on an even mesh through the zone: (its size, momenta, weights, energies, slopes)."""
        size = np.maximum(
            np.ceil(np.linalg.norm(b.crystal.reciprocal, axis=1) / BOHR / spacing).astype(int), 1
        )
        k, w = b.crystal.kpoints(size)
        tell(f'Bands on a mesh of {" x ".join(map(str, size))}: {len(k)} momenta')
        parts = np.array_split(k, max(1, min(self.cores, len(k) // 64)))
        found = list(self.each(lambda q: b.solve(q, slopes=True), parts))
        return size, k, w, *(np.concatenate([x[i] for x in found]) for i in (0, 1))

    def _without(self, path, empty, spacing):
        """The bands and the gap without spin-orbit coupling, to compare with. The cycle with it starts from here."""
        c, filled = self.crystal(spinor=False), math.ceil(self.electrons / 2 - 1e-9)
        r = self._solve(c, None, self.accuracy)
        b = self._basis(c, r, filled + empty)
        if self.hybrid:
            self._exchange(b, r)
        self.save(path_without=self._along(b, path))
        size, k, _, E, _ = self._mesh(b, spacing, self.say)
        if not self.odd and E[:, filled - 1].max() < E[:, filled].min():
            self.save(edges_without=self._extremes(b, k, E, size, filled)[0])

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
        count = count * self.holds / len(inside) / BIN  # states per eV, both spins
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

    def _extremes(self, b, k, E, size, n):
        """The top of the n filled and the bottom of the empty bands in the whole zone, and the smallest direct gap: from the best momenta of the mesh
        in ever smaller steps. ({name: eV or momentum}, {name: (height in Hartree, momentum)})"""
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
        return gap, out

    def _edges(self, b, k, E, size, masses):
        """The gap, and the energies close to its edges, whose curvature gives the masses."""
        n = self.filled
        gap, out = self._extremes(b, k, E, size, n)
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
        # all of them in the wedge, because only there the exact exchange is known for all momenta
        points = np.vstack([wedge(np.vstack([path, *edges])), np.unique(np.round(wedge(grid), 9), axis=0)])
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
            b = self._basis(crystals[i], r, n, points=points, waves=waves, start=basis)
            basis = b.basis
            parts.append((s[i], b, r.get('exchange')))
        parts.sort(key=lambda x: x[0])
        self.progress(
            nodes,
            total,
            f'The Hamiltonian at {len(points)} momenta and {nodes} strains: {basis.shape[1]} functions',
        )
        for _, b, exchange in parts:
            b.express(basis)
            if exchange:
                b.exchange(exchange)
        shapes = [b for _, b, _ in parts]
        outer = np.any([b.outer for b in shapes], axis=0)
        thin, waves = basis[outer], np.tile(shapes[0].m, (c.spinor + 1, 1))[outer]
        more = min(n + 2, basis.shape[1])
        stiff = np.mean([b.stiff for b in shapes])

        def bands(strains, some):
            """[strain, momentum, band] (eV)."""
            weights = [[np.prod([(x - q) / (p - q) for q in s if q != p]) for p in s] for x in strains]
            back = [
                2 * np.pi * np.linalg.inv(self.cell @ (np.eye(3) + x * pattern) / BOHR).T for x in strains
            ]

            def at(i):
                small, out = [b.matrix(points[i]) for b in shapes], []
                for w, turn in zip(weights, back):
                    e, y = lowest_eigenpairs(sum(a * h for a, h in zip(w, small)), more)
                    kinetic = (((waves + points[i]) @ turn) ** 2).sum(axis=1) / 2
                    out.append(rim(thin, kinetic, self.cutoff, e, y, stiff)[:n])
                return out

            return np.array(list(self.each(at, some))).transpose(1, 0, 2) * HARTREE

        v = self.filled
        out = {x: [] for x in ('s', 'bands', 'gap', 'direct', 'top', 'k_top', 'k_bottom')}
        self.progress(nodes + 1, total, f'Bands at {frames} strains')
        strains = np.linspace(-reach, reach, frames)
        for x, e in zip(strains, bands(strains, np.arange(len(points)))):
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
            p.set(r['V'], r['W'], shells=r['U'])
            e, y, _ = lowest(p, n, None, 1e-5)
            if self.hybrid:
                e = states_at(r['exchange'], p, n, y, 1e-5)[0]
            return e * HARTREE

        true, mine = np.array(list(self._alone(exact, some))), bands([x], some)[0]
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
