"""GPAW job script for a quantum dot or a film of dots: its atoms relax, then its levels are compared with the bands of the crystal it was cut from.
dots.py builds the dot, dot_levels.py turns the numbers into an answer.

dots() returns the part of calc.py that follows the shared header (see gpaw.py)."""

import itertools

import numpy as np

from .. import dot_levels
from .. import methods as M
from .. import structures as S
from ..grids import WIDE, kgrid
from . import gpaw_full

CASES = """
# ---- the crystal that the dot was cut from, and the atoms of the dot: 0 inside, 1 at its surface, 2 those that close the surface
{crystal}CRYSTAL_KPTS = {kpts}
ZONES = np.array({zones})
RELAX, LEVELS = {relax!r}, {levels!r}
STEPS = {steps}
SETTLED = 1e-6                                                # limit for states in a fixed potential: energies are good to 0.001 meV


def describe(at, way, **kw):
    \"\"\"Attach a calculator. way: 'orbitals', atomic orbitals, two for each valence shell and one to polarise it (fast), or 'waves', plane waves (accurate).\"\"\"
    if way == 'orbitals':
        kw.update(mode='lcao', basis='dzp', h=0.2)
    return attach(at, **kw)

{potentials}

def by_element(calc, at, atoms_there):
    \"\"\"The mean of site_potentials() over these atoms, for each element.\"\"\"
    v, names = site_potentials(calc, at), np.array(at.get_chemical_symbols())
    return {{str(e): float(np.mean([v[a] for a in atoms_there if names[a] == e])) for e in sorted(set(names[atoms_there]))}}
"""

CRYSTAL = """
progress(0, STEPS, 'The crystal')
{ends}
calc = describe(crystal, LEVELS, kpts={{'size': CRYSTAL_KPTS, 'gamma': True}}{free})
crystal.get_potential_energy()
count = calc.get_number_of_electrons()
show = int(np.ceil(count / 2 + abs(calc.get_magnetic_moment()) / 2)) + 4
line = calc.fixed_density(kpts=also, symmetry='off', nbands=show + 6, convergence={{'bands': show, 'eigenstates': SETTLED}}, txt='crystal_bands.txt')
(on_grid, k), spins = eigenvalues(calc), calc.get_number_of_spins()
k = np.concatenate([k, also])
e = [np.concatenate([on_grid[s, :, :show], [line.get_eigenvalues(kpt=i, spin=s)[:show] for i in range(len(also))]]) for s in range(spins)]
reference = {{'gap': edges(np.array(e), k, count, fermi_level(calc), 3 - spins),
             'potential': by_element(calc, crystal, np.arange(len(crystal)))}}
{soc}{spheres}save(dots={{'crystal': reference}})
"""
PATH = (
    'also = crystal.cell.bandpath({path}npoints=60).kpts           # the grid may miss the ends of the bands'
)
ENDS = """# The grid may miss the ends of the bands. PBE finds them in seconds, and the exact exchange is then needed at these two momenta only.
scout = describe(crystal, LEVELS, xc='PBE', kpts={{'size': CRYSTAL_KPTS, 'gamma': True}})
crystal.get_potential_energy()
also, follow, full = crystal.cell.bandpath({path}npoints=60).kpts, scout.fixed_density, round(scout.get_number_of_electrons() / 2)
line = follow(kpts=also, symmetry='off', nbands=full + 8, convergence={{'bands': full + 2, 'eigenstates': SETTLED}}, txt='crystal_scout.txt')
line = np.array([line.get_eigenvalues(kpt=i) for i in range(len(also))])
also = also[[line[:, full - 1].argmax(), line[:, full].argmin()]]"""
CRYSTAL_SOC = """both = np.concatenate([spin_orbit(calc)[0][:, :2 * show], spin_orbit(line)[0][:, :2 * show]])[None]
reference['gap_soc'] = edges(both, np.concatenate([calc.get_bz_k_points(), also]), count, fermi_level(calc), 1)
"""
SPHERES = """
# ---- the bands on spheres of momenta around both edges: what an electron or a hole pays for being locked up in a wider dot (dot_levels.py)
edge = reference.get('gap_soc') or reference['gap']
if not edge['metal']:
    share = np.array({share})
    away = np.array({directions}) @ np.linalg.inv(2 * np.pi * crystal.cell.reciprocal())
    radius = {far:.6f} * np.array({steps})                       # 1/Angstrom
    turns = np.array({turns})
    points, parts = [], []
    for centre in np.array([edge['k_vbm'], edge['k_cbm']]):
        moved = centre @ turns - centre
        own = turns[np.abs(moved - np.rint(moved)).max(axis=1) < 1e-4]
        # directions that a symmetry of the crystal turns into each other cost the same: one of them is computed for all
        same = (np.abs((away @ own)[:, :, None] - away).max(axis=3) < 1e-6).any(axis=0)
        first, which = np.unique(same.argmax(axis=1), return_inverse=True)
        parts.append(np.bincount(which, share))
        points += [centre] + [centre + q * d for q in radius for d in away[first]]
    ball = calc.fixed_density(kpts=points, symmetry='off', nbands=show + 6, convergence={{'bands': show, 'eigenstates': SETTLED}}, txt='crystal_spheres.txt')
    if 'gap_soc' in reference:
        states, holds = spin_orbit(ball)[0], 1
    else:
        states, holds = np.sort(np.concatenate(eigenvalues(ball)[0], axis=1), axis=1), 3 - spins
    n = round(count / holds)
    below, above = np.split(states, [1 + len(radius) * len(parts[0])])
    top, bottom = below[0, n - 1], above[0, n]
    holes, electrons = int((below[0, :n] > top - 0.005).sum()), int((above[0, n:] < bottom + 0.005).sum())
    # bands that meet at the edge share the cost: the mean of all of them, over all directions
    down = top - below[1:, n - holes:n].mean(axis=1).reshape(len(radius), -1) @ parts[0]
    up = above[1:, n:n + electrons].mean(axis=1).reshape(len(radius), -1) @ parts[1] - bottom
    reference['spheres'] = {{'momentum': radius.tolist(), 'filled': down.tolist(), 'empty': up.tolist()}}
"""

MOVE = """
progress(1, STEPS, 'Relaxing the dot')
describe(atoms, RELAX)
save(relaxed=downhill(atoms, {fmax:g}, {most}, 'relax.log', at=(1, STEPS, 'Dot')))
"""

STATES = '''
progress(2, STEPS, 'The levels of the dot')
calc = describe(atoms, LEVELS, nbands=-{spare}, convergence=dict(CONVERGENCE, bands=-{unsure}, eigenstates=SETTLED))
energy = float(atoms.get_potential_energy())
nel, nspin = calc.get_number_of_electrons(), calc.get_number_of_spins()
e, k = eigenvalues(calc)
gap = edges(e, k, nel, fermi_level(calc), 3 - nspin)
save(energy_eV=energy, gap=gap, nelectrons=float(nel), nk_ibz=len(k), forces=atoms.get_forces().tolist(), symbols=atoms.get_chemical_symbols(),
     positions=atoms.get_positions().tolist())
if nspin == 2:
    save(magnetic_moments=[float(m) for m in calc.get_magnetic_moments()], total_moment=float(calc.get_magnetic_moment()))


def zero(k):
    """The number of zero momentum in this list, or of the momentum nearest to it."""
    return int(np.argmin(np.linalg.norm(np.asarray(k), axis=1)))


def owners(at, shape, size=600000):
    """The atom to which each point of the grid belongs: the nearest one, measured from the covalent radius."""
    reach, near = covalent_radii[at.numbers], []
    copies = [np.array(n) @ at.cell[:] for n in itertools.product((-1, 0, 1), repeat=3)]
    tree = cKDTree(np.concatenate([at.positions + c for c in copies]))
    for part in np.array_split(np.arange(np.prod(shape)), np.prod(shape) // size + 1):
        points = np.stack(np.unravel_index(part, shape), axis=1) / shape @ at.cell[:]
        d, a = tree.query(points, k=min(6, len(tree.data)))
        a %= len(at)
        near.append(a[np.arange(len(a)), np.argmin(d - reach[a], axis=1)])
    return np.concatenate(near)


def shares(calc, at, spin, kpt, bands):
    """How much of these states lies inside the dot, at its surface and on the atoms that close it."""
    zone, out = None, []
    rest = np.zeros((len(bands), 3))                          # what the smooth waves miss inside the spheres of the atoms
    wfs = calc.wfs
    for q in wfs.kpt_u:                                       # each process has some of the k-points and atoms
        if (q.s, q.k) == (spin, kpt):
            for a, P in q.projections.items():
                rest[:, ZONES[a]] += np.einsum('ni,ij,nj->n', P.conj(), wfs.setups[a].dO_ii, P).real[bands]
    world.sum(rest)
    for n, more in zip(bands, rest):
        rho = np.abs(calc.get_pseudo_wave_function(band=n, kpt=kpt, spin=spin, periodic=True)) ** 2
        if zone is None:
            zone = ZONES[owners(at, rho.shape)]
        w = np.bincount(zone, rho.ravel(), 3) * at.get_volume() / rho.size + more
        out.append(np.round(w / w.sum(), 4).tolist())
    return out


# ---- the states next to the gap, at zero momentum: energy, and the part of the dot they live in
filled = [int((e[s, zero(k)] < np.atleast_1d(fermi_level(calc))[min(s, np.size(fermi_level(calc)) - 1)]).sum()) for s in range(nspin)]
states = []
for s in range(nspin):
    first, last = max(0, filled[s] - {below}), min(e.shape[2] - {unsure}, filled[s] + {above})
    states.append({{'first': first, 'filled': filled[s], 'e': e[s, zero(k), first:last].tolist(), 'zones': shares(calc, atoms, s, zero(k), list(range(first, last)))}})
found = {{'crystal': reference, 'levels': states, 'potential': by_element(calc, atoms, INSIDE)}}
save(dots=found)
'''

SOC_LEVELS = """
# ---- the same levels with spin-orbit coupling
mixed, every = spin_orbit_states(calc), calc.get_bz_k_points()  # at each momentum of the grid
split = np.asarray(mixed.eigenvalues())[None]
save(gap_soc=edges(split, every, nel, fermi_level(calc), 1))
n = round(nel)
low, high = max(0, n - 2 * {below}), n + 2 * {above}             # each of them holds one electron, not two
found['levels_soc'] = {{'first': low, 'filled': n, 'e': split[0, zero(every), low:high].tolist()}}
save(dots=found)
"""

AMPLITUDES = '''

def missing(setup, q):
    """What the smooth waves miss in <a| exp(i q r) |b> around the nucleus of this kind of atom: [momentum, a, b]. q: vectors in 1/Bohr."""
    grid, l = setup.rgd, list(setup.l_j)
    begin, angles = np.cumsum([0] + [2 * x + 1 for x in l]), gaunt(max(l))
    length = np.linalg.norm(q, axis=1)
    size, which = np.unique(np.round(length, 10), return_inverse=True)
    unit = q / np.maximum(length, 1e-12)[:, None]
    waves = [spherical_jn(n, size[:, None] * grid.r_g) for n in range(2 * max(l) + 1)]
    out = np.zeros((len(q), begin[-1], begin[-1]), complex)
    for a, b in itertools.product(range(len(l)), repeat=2):
        extra = setup.data.phi_jg[a] * setup.data.phi_jg[b] - setup.data.phit_jg[a] * setup.data.phit_jg[b]
        for n in range(abs(l[a] - l[b]), l[a] + l[b] + 1, 2):
            radial = 1j ** n * grid.integrate(waves[n] * extra)[which]
            for m in range(n ** 2, (n + 1) ** 2):
                angle = angles[l[a] ** 2:(l[a] + 1) ** 2, l[b] ** 2:(l[b] + 1) ** 2, m]
                if angle.any():
                    out[:, begin[a]:begin[a + 1], begin[b]:begin[b + 1]] += (radial * Y(m, *unit.T))[:, None, None] * angle
    return out


def thinned(wave, shape):
    """A wave on fewer points: the same Fourier components, without those that are too fast for the thinner grid."""
    f = np.fft.fftn(wave)
    for axis, n in enumerate(shape):
        f = np.take(f, np.fft.fftfreq(n, 1 / n).astype(int), axis=axis)
    out = np.fft.ifftn(f) * (np.prod(shape) / wave.size)
    return out.real if np.isrealobj(wave) else out


class Steps:
    """<i| exp(i q r) - 1 |f> between states i and f at one momentum of the grid, with the full waves around the nuclei. The 1 adds nothing between two
    different states; taking it off removes what is left of their overlap on this grid. low, high: ranges of i and f. q: vectors up to `far`, in 1/Angstrom."""

    def __init__(self, calc, at, spin, kpt, low, high, far):
        cell, wfs, begin = at.cell[:], calc.wfs, min(low[0], high[0])
        bands = np.arange(begin, max(low[-1], high[-1]) + 1)
        self.low, self.high = (slice(x[0] - begin, x[-1] + 1 - begin) for x in (low, high))
        self.cell, shape, waves = cell, None, []
        for n in bands:
            wave = calc.get_pseudo_wave_function(band=int(n), kpt=kpt, spin=spin, periodic=True)
            if shape is None:
                # waves up to 7/Angstrom (0.3 % of the strength in O2, less elsewhere), and room for q, so that no product of two folds back onto it
                shape = [min(m, 2 * int(np.ceil((7 + far / 2) * np.linalg.norm(c) / (2 * np.pi))) + 2) for m, c in zip(wave.shape, cell)]
            thin = thinned(wave, shape).ravel()
            waves.append(thin.astype(np.float32 if np.isrealobj(thin) else np.complex64))
        self.waves, self.piece = np.array(waves), abs(np.linalg.det(cell)) / np.prod(shape)
        self.inner = [np.zeros((len(bands), s.ni), complex) for s in wfs.setups]
        for u in wfs.kpt_u:                                   # each process has some of the k-points and atoms
            if (u.s, u.k) == (spin, kpt):
                for a, P in u.projections.items():
                    self.inner[a][:] = P[bands]
        for P in self.inner:
            world.sum(P)
        x = at.get_scaled_positions(wrap=False)
        middle = x.mean(axis=0)                               # distances are counted from the middle of the dot, which may touch a face of the cell
        self.points = [(np.arange(n) / n - m + 0.5) % 1 - 0.5 for n, m in zip(shape, middle)]
        self.places = ((x - middle + 0.5) % 1 - 0.5) @ cell
        self.kinds = {}
        for a, s in enumerate(wfs.setups):
            self.kinds.setdefault(id(s), (s, []))[1].append(a)

    def matrix(self, q, fix):
        """<i| exp(i q r) |f>. fix: the parts around the nuclei, one matrix for each kind of atom with the numbers of these atoms."""
        x, y, z = (np.exp(1j * (q @ c) * p).astype(np.complex64) for c, p in zip(self.cell, self.points))
        turn = (x[:, None, None] * y[:, None] * z).ravel()
        out = (self.waves[self.low].conj() * turn) @ self.waves[self.high].T * self.piece
        for Q, atoms in fix:
            for a in atoms:
                out = out + np.exp(1j * q @ self.places[a]) * self.inner[a][self.low].conj() @ Q @ self.inner[a][self.high].T
        return out

    def __call__(self, q):
        """[i, f] for each of these momenta that belongs to this process, as (number, matrix)."""
        q = np.concatenate([np.zeros((1, 3)), q])
        fix = [(missing(s, q * Bohr), atoms) for s, atoms in self.kinds.values()]
        still = self.matrix(q[0], [(Q[0], atoms) for Q, atoms in fix])
        for j in range(world.rank, len(q) - 1, world.size):
            yield j, self.matrix(q[j + 1], [(Q[j + 1], atoms) for Q, atoms in fix]) - still
'''
MIXTURES = '''

class Mixtures:
    """The same between levels with spin-orbit coupling. Each of them is a mixture of the levels without it: mix[level, 2 * band + spin]."""

    def __init__(self, calc, at, kpt, mix, low, high, far):
        some = mix[np.r_[low, high]]
        weight = (np.abs(some) ** 2).reshape(len(some), -1, 2).sum(axis=2).max(axis=0)
        bands = np.flatnonzero(weight > 1e-5)                 # with 1e-3 the strengths in a PbS dot are 0.8 % off
        bands = np.arange(bands[0], bands[-1] + 1)
        some = some.reshape(len(some), -1, 2)[:, bands].reshape(len(some), -1)
        size, turn = np.linalg.eigh(some @ some.conj().T)     # without the bands left out they are no longer quite orthogonal
        some = (turn / np.sqrt(size) @ turn.conj().T @ some).reshape(len(some), -1, 2)
        self.low, self.high = some[:len(low)].conj(), some[len(low):]
        self.spins = [Steps(calc, at, s, kpt, bands, bands, far) for s in range(calc.get_number_of_spins())]

    def __call__(self, q):
        for both in zip(*[steps(q) for steps in self.spins]):
            up, down = both[0][1], both[-1][1]
            yield both[0][0], self.low[:, :, 0] @ up @ self.high[:, :, 0].T + self.low[:, :, 1] @ down @ self.high[:, :, 1].T
'''
KINDS = """
# ---- between which levels: windows holds those kept for the page, ladders all of them; each takes `holds` electrons
here, unsure, holds = zero(k), {unsure}, 3 - nspin
windows, ladders, tops = states, [e[s, here] for s in range(nspin)], filled
ways = [functools.partial(Steps, calc, atoms, s, here) for s in range(nspin)]
"""
KINDS_SOC = """
# ---- between which levels: those with spin-orbit coupling. windows holds the ones kept for the page, ladders all of them
here, unsure, holds = zero(k), 2 * {unsure}, 1
windows, ladders, tops = [found['levels_soc']], [split[0, zero(every)]], [n]
ways = [functools.partial(Mixtures, calc, atoms, here, mixed.eigenvectors()[zero(every)])]
"""
LIGHT = """
# ---- which steps from a filled to an empty level light can drive: dipoles between the two (electron charge x Angstrom)
progress(3, STEPS, 'Light')
small, dipoles = 0.003, []                                    # 1/Angstrom: exp(i q r) = 1 + i q r
for x, way in zip(windows, ways):
    low, high = np.arange(x['first'], x['filled']), np.arange(x['filled'], x['first'] + len(x['e']))
    step, jump = way(low, high, small), np.zeros((3, len(low), len(high)), complex)
    for j, m in step(small * np.concatenate([np.eye(3), -np.eye(3)])):
        jump[j % 3] += (1 if j < 3 else -1) * m / (2j * small)
    world.sum(jump)
    dipoles.append({'square': np.round((np.abs(jump) ** 2).sum(axis=0), 6).tolist()})
found['dipoles' if windows is states else 'dipoles_soc'] = dipoles
save(dots=found)
"""
BANDS = """
# ---- bands of the film: they are as wide as neighbouring dots share electrons
progress(3, STEPS, 'Bands of the film')
path = atoms.cell.bandpath({path}npoints={points})
low, high = min(filled) - {below}, max(filled) + {above}
film = calc.fixed_density(kpts=path.kpts, symmetry='off', nbands=high + {unsure}, convergence={{'bands': high, 'eigenstates': SETTLED}}, txt='bands.txt')
rows = np.array([[film.get_eigenvalues(kpt=i, spin=s)[:high] for i in range(len(path.kpts))] for s in range(nspin)])
x, ticks, names = path.get_linear_kpoint_axis()
found['bands'] = {{'x': (2 * np.pi * x).tolist(), 'ticks': [[float(2 * np.pi * v), n] for v, n in zip(ticks, names)], 'first': max(0, low), 'filled': filled,
                  'e': rows[:, :, max(0, low):].tolist()}}
save(gap_path=edges(rows, path.kpts, nel, fermi_level(calc), 3 - nspin), dots=found)
"""
BANDS_SOC = """
# ---- the same with spin-orbit coupling: one electron in each band
low, high, n = 2 * max(0, low), 2 * high, round(nel)
rows, scalar = spin_orbit(film)[:, :, :high], RESULTS['gap_path']
found['bands'].update(soc=True, first=low, filled=[n], e=rows[:, :, low:].tolist())
save(gap_path=edges(rows, path.kpts, nel, fermi_level(calc), 1), gap_path_scalar=scalar, dots=found)
"""
MOMENTA = """
# ---- the same steps at finite momentum: what a dark-matter particle or a fast electron can drive (dot_response.py)
progress(3, STEPS, 'Steps at finite momentum')
lengths, step_eV = np.array({lengths}), 0.02                     # 1/Angstrom, eV
rays, share = np.array({rays}), np.array({share})                # half a sphere: q and -q do the same
turned = Rotation.random(len(lengths), random_state=1).as_matrix()  # other directions for every length, so that their errors do not add up
vectors = np.concatenate([length * rays @ t for length, t in zip(lengths, turned)])
# steps to levels that were not computed begin at this energy
complete = min(float(levels[-unsure] - levels[top - 1]) for levels, top in zip(ladders, tops))
slices = int(np.ceil(complete / step_eV)) + 1
strength = np.zeros((len(lengths), slices + 1))
for levels, top, way in zip(ladders, tops, ways):
    low = np.flatnonzero(levels[:top] > levels[top] - complete)
    high = np.arange(top, len(levels) - unsure)
    energy_if = levels[high] - levels[low][:, None]
    wanted = energy_if < complete
    place = energy_if[wanted] / step_eV
    left = place.astype(int)                                     # each step is shared between the two nearest slices, so that its mean energy stays
    for j, m in way(low, high, lengths[-1])(vectors):
        weight = holds * share[j % len(rays)] / lengths[j // len(rays)] ** 2 * np.abs(m[wanted]) ** 2
        for where, part in ((left, 1 - place + left), (left + 1, place - left)):
            strength[j // len(rays)] += np.bincount(where, weight * part, slices + 1)
world.sum(strength)
smallest = min(float(levels[t]) for levels, t in zip(ladders, tops)) - max(float(levels[t - 1]) for levels, t in zip(ladders, tops))
first = max(0, int(smallest / step_eV) - 1)
found['momentum'] = {{'q': lengths.tolist(), 'first': first, 'step': step_eV, 'complete': complete, 'soc': windows is not states,
                     'square': [[float(f'{{v:.4g}}') for v in row[first:]] for row in strength]}}
save(dots=found)
"""


def needs_waves(p):
    """Whether GPAW can use the functional of these parameters with plane waves only: with atomic orbitals it knows neither exact exchange nor the density of
    kinetic energy that meta-GGAs ask for."""
    if not p.get('functional'):
        return False
    f = M.functional_of(p)
    return bool(f.get('hybrid')) or gpaw_full.meta_gga(f, p)


def plan(job):
    """What the options of a run mean for this dot: {'relax' and 'levels': 'orbitals' or 'waves' (relax: '' for atoms that stay), 'empty': number of empty
    levels that are shown, 'far': number of those that the steps at finite momentum need, 0 without them}."""
    p, info = job.get('params') or {}, (job.get('extra') or {}).get('info') or {}
    o, atoms = p.get('options') or {}, len(job['structure']['atoms'])
    levels, relax = o.get('levels') or 'auto', o.get('relax_in') or 'auto'
    waves = needs_waves(p)
    if levels == 'auto':
        levels = 'waves' if waves else dot_levels.usual(atoms)
    if relax == 'auto':
        relax = 'waves' if waves else 'orbitals'
    return {
        'relax': relax if o.get('relax', True) else '',
        'levels': levels,
        'empty': (empty := int(o.get('empty') or min(40, max(12, info.get('inner', atoms) // 3)))),
        # the steps at finite momentum need more empty levels, one for each atom
        'far': max(empty, atoms) if o.get('scatter') and info.get('film') == 'single' else 0,
    }


def directions(normal=None):
    """Unit vectors and their weights. The mean over them is that over the sphere, exactly so for polynomials up to degree 7 (corners, edges and faces of a
    cube). normal: that of a single layer, whose electrons only move in its plane: twelve directions there."""
    if normal is not None:
        a = np.arange(12) * np.pi / 6
        first = np.linalg.svd(np.reshape(normal, (1, 3)))[2][1:]  # two vectors at right angles to it
        return np.c_[np.cos(a), np.sin(a)] @ first, np.full(12, 1 / 12)
    v = np.array([x for x in itertools.product((-1, 0, 1), repeat=3) if any(x)], float)
    size = (v**2).sum(axis=1)
    return v / np.sqrt(size)[:, None], np.select([size == 1, size == 2], [1 / 21, 4 / 105], 9 / 280)


def symmetry(crystal, magnet, soc):
    """Integer matrices that turn momenta (rows, in units of the reciprocal cell) into others with the same energies. A magnetic order can break every symmetry
    of the crystal but the one between k and -k, and spin-orbit coupling breaks that one too."""
    if magnet:
        return [np.eye(3, dtype=int), *([] if soc else [-np.eye(3, dtype=int)])]
    return S.rotations(crystal)


def spheres(job, crystal, turns):
    """The part of the script that looks at the bands of the crystal around their edges. turns: see symmetry()."""
    flat = S.vacuum_axis(crystal)
    normal = None if flat is None else np.cross(crystal.cell[flat - 1], crystal.cell[flat - 2])
    v, w = directions(normal)
    return SPHERES.format(
        directions=np.round(v, 12).tolist(),
        share=np.round(w, 12).tolist(),
        far=dot_levels.momentum(dot_levels.across(job), flat is not None),
        steps=[0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 1.0],
        turns=np.array(turns).tolist(),
    )


def crystal_grid(crystal, p):
    """The momenta for the crystal; fewer with exact exchange, as in grids.own_grids()."""
    exact = p.get('functional') and M.functional_of(p).get('hybrid')
    return tuple(kgrid(crystal, 0.25 * (WIDE if exact else 1), S.vacuum_axis(crystal)))


# the module moved in GPAW 26
ANGLES = [
    'try:',
    '    from gpaw.sphere.gaunt import gaunt',
    '    from gpaw.sphere.spherical_harmonics import Y',
    'except ImportError:',
    '    from gpaw.gaunt import gaunt',
    '    from gpaw.spherical_harmonics import Y',
]


def imports(imp, job):
    imp.insert(1, 'import itertools')
    imp.insert(1, 'import functools')
    imp.insert(imp.index('from ase import Atoms') + 1, 'from ase.data import covalent_radii')
    imp.append('from scipy.spatial import cKDTree')
    if job['extra']['info']['film'] == 'single':
        imp += [
            'from scipy.spatial.transform import Rotation',
            'from scipy.special import spherical_jn',
            'from ase.units import Bohr',
            *ANGLES,
        ]


def dots(p, s, o, f, c):
    from .gpaw import DOWNHILL, SITE_POTENTIALS, _atoms

    job = c['job']
    x = job.get('extra') or {}
    if not x.get('crystal'):
        raise ValueError('a dot needs the crystal it was cut from (use the builder of the Interfaces page)')
    info, way = x['info'], plan(job)
    single, soc = info['film'] == 'single', bool(p.get('soc'))
    crystal = S.from_dict(x['crystal'])
    # moments that only the dot has must not go into the crystal: it starts with some only where its elements are magnetic
    magnet = p.get('spin') and (
        crystal.get_initial_magnetic_moments().any() or set(M.MAGMOM) & set(crystal.symbols)
    )
    moments = M.initial_moments(x['crystal'], {**p, 'unpaired': 0}) if magnet else None
    # plane waves find the highest levels step by step: with 16 more above them than asked for, Si29H36 needs 16 steps, with 4 more it needs 39
    spare = max(16, len(job['structure']['atoms']) * 2 // 5) if way['levels'] == 'waves' else 4
    names = {'below': 40, 'above': way['empty'], 'unsure': spare}
    text = (DOWNHILL.strip('\n') + '\n\n' if way['relax'] else '') + CASES.format(
        crystal=_atoms('crystal', x['crystal'], moments),
        kpts=crystal_grid(crystal, p),
        zones=info['zones'],
        relax=way['relax'],
        levels=way['levels'],
        steps=4,
        potentials=SITE_POTENTIALS,
    )
    # where a dot is so small that every atom is at its surface, all of it stands for the inside
    text += 'INSIDE = np.flatnonzero(ZONES == min(ZONES))\n'
    free = ', occupations=FermiDirac(SMEARING)' if p.get('unpaired') else ''
    exact = M.functional_of(p).get('hybrid') and not magnet
    text += CRYSTAL.format(
        free=free,
        ends=(ENDS if exact else PATH).format(path=S.path_arguments(crystal)),
        soc=CRYSTAL_SOC if soc else '',
        spheres=spheres(job, crystal, symmetry(crystal, magnet, soc)),
    )
    if way['relax']:
        text += MOVE.format(fmax=float(p['fmax']), most=int(o.get('max_steps') or 60))
    text += STATES.format(spare=max(way['empty'], way['far']) + names['unsure'], **names)
    if soc:
        text += SOC_LEVELS.format(**names)
    if single:
        text += AMPLITUDES + (MIXTURES if soc else '')
        text += (KINDS_SOC if soc else KINDS).format(**names) + LIGHT
        if way['far']:
            v, w = directions()
            half = len(v) // 2
            text += MOMENTA.format(
                lengths=np.round(np.geomspace(0.05, 8, 36), 5).tolist(),
                rays=np.round(v[:half], 12).tolist(),
                share=np.round(2 * w[:half], 12).tolist(),
                **names,
            )
    else:
        text += BANDS.format(
            path=S.path_arguments(S.from_dict(s)), points=int(o.get('npoints') or 30), **names
        )
        text += BANDS_SOC if soc else ''
    return text + "\nprogress(STEPS, STEPS, 'Done')\n"
