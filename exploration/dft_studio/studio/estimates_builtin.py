"""How long the built-in engine takes, and how much memory it needs.

Seconds on one core. The constants of the ground state come from 21 crystals and molecules with 1 to 128 atoms, two of them with spin-orbit coupling;
those of the bands from Si, GaAs, NaCl, MgO, Al, Cu, GaN and PbTe; those for light from Si, GaAs with and without the coupling, GaN, MgO, BN, MoS2, Al
and Cu, and at finite momentum from Si, AlAs, GaAs, BN, Al and Cu."""

import math

import numpy as np

from . import adsorption, facets, heat, stm
from . import methods as M
from . import structures as S
from . import tools as T
from .engines import gpaw_barrier, gpaw_conduct, gpaw_dynamics, gpaw_heat, gpaw_transport, supercells
from .engines.builtin import BERRY
from .engines.gpaw_excited import states_below
from .grids import element_grid, reference_grid
from .planewave.team import together
from .units import BOHR

NEAR = 0.7  # part of the time for a cycle that starts from the one before
PREPARED = 0.5  # and for one that several before it have prepared
PASSING = 0.6  # and for one on the way to rest, which is less exact (Calculation.enough)


COMPARED = ('slab', 'facets', 'adsorb', 'interface', 'defect')  # goals that compute other crystals as well


class Work:
    """One run of the engine. filled: filled states at a momentum. spare: empty ones that the basis for the bands takes in. scf: seconds of one
    self-consistent run of the cell. real: whether the states are real numbers, which halves the arithmetic. spins: 2 for a magnet, whose states are
    computed for each direction of the spin; differ: 2 if the bands of both differ as well."""

    def __init__(self, at, p, npw, nk, ne, extra=None):
        self.at, self.p, self.o, self.extra = at, p, p.get('options') or {}, extra
        self.nk, self.ne, self.soc = nk, ne, bool(p.get('soc'))
        self.waves = npw
        self.npw = 2 * npw if self.soc else npw  # states of two components
        self.filled, self.spare = (ne, 16) if self.soc else (math.ceil(ne / 2), 8)
        self.real = S.inversion_centre(at) is not None and not self.soc
        self.hybrid = bool(M.functional_of(p).get('hybrid'))
        moments = M.initial_moments(S.to_dict(at), p) or [] if p.get('spin') else []
        self.spins = 2 if p.get('spin') else 1
        self.differ = 1 if any(moments) and abs(sum(moments)) < 1e-6 else self.spins
        if self.spins == 2:
            self.filled += math.ceil(abs(sum(moments)) / 2)
        # a magnet is computed with a smearing, because nobody knows beforehand how it divides its electrons
        self.metal = bool(ne % 2) or float(p.get('smearing') or 0) > 0.05 or self.spins == 2
        self.steps = 6 if self.soc else 12 if self.spins == 2 else 8
        self.density = 1.5e-5 * self.npw  # seconds of a step for the potential and the mixing
        self.scf = self._cycle()

    def of(self, structure, kpts):
        """The run of another crystal of the same kinds of atoms, about as many electrons each, with the same settings."""
        at = S.from_dict(structure)
        npw = self.waves * at.get_volume() / self.at.get_volume()
        ne = 2 * round(self.ne * len(at) / len(self.at) / 2)
        return Work(at, {**self.p, 'kpts': list(kpts), 'options': {}}, npw, T.ibz(at, kpts), ne)

    @property
    def rest(self):
        """Steps until the atoms are at rest, in runs of the cell. Mostly 2 to 4 for up to 12 atoms and 3 to 9 for 20."""
        return PASSING * min(40, 2.5 + 0.2 * len(self.at))

    # ------------------------------------------------------------ electron cycles

    def wave(self, size, filled, centre=False, zero=True):
        """Seconds for one plane wave of one state in one step. Without an inversion centre the states are real as well where 2k is a whole number."""
        alone = zero and max(size) <= 2 and not self.soc and not self.hybrid
        return 1.0e-6 + 3.5e-9 * filled if centre or alone else 1.5e-6 + 8e-9 * filled

    def bands(self, filled):
        """States that a cycle computes."""
        return max(filled + 2, 1.2 * filled) if self.metal else filled + 2

    @property
    def points(self):
        """Of the grid for the products of two states."""
        return 19 * self.npw / (2 if self.soc else 1)

    @property
    def product(self):
        """Seconds for one product of two states in the exact exchange, there and back."""
        return (90e-9 if self.soc else 55e-9) * self.points

    @property
    def sums(self):
        """Filled states at all momenta, which the exact exchange sums over."""
        return math.prod(self.p['kpts']) * self.filled

    def _cycle(self):
        states = self.spins * self.nk * self.bands(self.filled) * self.npw
        t = self.steps * (states * self.wave(self.p['kpts'], self.filled, self.real) + self.density)
        if M.kinetic(self.p):
            t *= 2  # the product with the potential of the kinetic energy takes six more transforms
        if self.hybrid:
            # five rounds with new exchange and a cycle of the electrons in each. Then some empty states meet all filled ones
            pairs = T.ibz_pairs(self.at, self.p['kpts']) * self.filled**2
            t = 5 * t + self.spins * self.product * (5 * pairs + 4 * self.sums)
        return t

    def moved(self, cell, count=1, zero=True):
        """A larger crystal, repeated so often, in which atoms have moved: `count` such arrangements. No symmetry is left but that of k and -k, and the
        states grow with the cell. zero: whether the momenta include zero."""
        size = [math.ceil(a / b - 1e-9) for a, b in zip(self.p['kpts'], cell)]
        n, k = math.prod(cell), math.prod(size)
        filled = n * self.filled
        states = self.spins * S.distinct(size, zero) * (self.bands(filled) - 2) * n * self.npw
        one = self.steps * (states * self.wave(size, filled, zero=zero) + n * self.density)
        one *= 2 if M.kinetic(self.p) else 1
        if self.hybrid:
            one = 5 * one + 5 * self.spins * n * self.product * (k**2 + 3) / 4 * filled**2
        return one * (1 + NEAR * (count - 1))

    def shaken(self, cell):
        """All arrangements that the vibrations of a supercell need."""
        return self.moved(cell, supercells.count(self.at, cell))

    # ------------------------------------------------------------ the reduced basis

    def basis(self, spare):
        """The states that make the basis, `spare` of them empty."""
        each = 7.5e-5 if self.real else 20e-5 if self.soc else 12e-5
        t = 0.5 + self.npw * (self.filled + spare) * each
        if self.hybrid:  # the exchange in that basis: first the products of all states from a few points, then the sums over the filled ones
            both = 3e-5 * (self.filled + spare) + 2.5e-6 * self.sums
            t += 3 + self.points * both * (1.5 if self.soc else 1)
        return self.differ * t

    @property
    def small(self):
        """The bands at one momentum from that basis, which has about nine functions for each band, or ten."""
        each = (10.5 if self.soc else 9.3) * (self.filled + self.spare)
        return self.differ * (0.001 + 1e-9 * each**3 * (2 if self.hybrid and not self.soc else 1))

    def mesh(self, spacing):
        """Momenta so far apart (1/A)."""
        return (
            np.ceil(np.linalg.norm(self.at.cell.reciprocal(), axis=1) * 2 * np.pi / spacing)
            .astype(int)
            .tolist()
        )


# ---------------------------------------------------------------- one function for each question


def _relax(w):
    return w.scf * (1 + w.rest)


def _elastic(w):
    """Every strain up and down, and some steps of the atoms in each; from Si and MgO."""
    moves = NEAR * (1 + 2 * PREPARED) if len(w.at) > 1 else NEAR
    return sum(2 * moves * w.scf / w.nk * T.ibz(x, w.p['kpts']) for x in S.strained(w.at, 0.01))


def _phonons(w):
    return w.shaken([int(v) for v in w.o.get('supercell') or [2, 2, 2]])


def _heat(w):
    x = gpaw_heat.plan(w.p, S.to_dict(w.at), w.o)
    rest = 1 + PREPARED * (8 if x['shape'] else 4 if x['inner'] else 0)
    shaken = len(x['shaken'])
    return NEAR * rest * w.scf * (len(heat.SIZES) + shaken) + shaken * w.shaken(x['supercell'])


def _conduct(w):
    x = gpaw_conduct.plan(w.p, S.to_dict(w.at), w.o)
    rest = w.scf * (1 + PREPARED * 6) if x['inner'] else 0
    return rest + w.shaken(x['supercell']) + w.moved(x['shaken'], x['snapshots'], x['zero'])


def _barrier(w):
    job = {'params': w.p, 'structure': S.to_dict(w.at), 'extra': w.extra}
    between, aside, swing, learn = gpaw_barrier.defaults(job)
    kpts = w.p['kpts']
    # momenta without symmetry; on the way there may be a mirror plane or an axis
    alone = S.distinct(kpts, True) / w.nk
    # on the way and with a pushed atom there is no inversion centre
    slower = w.wave(kpts, w.filled) / w.wave(kpts, w.filled, w.real)
    grid, last = gpaw_barrier.dense_grid(job), 0
    if w.o.get('dense') != 'never' and grid != list(kpts) and w.p.get('smearing', 0) >= 0.05:  # a metal
        last = w.scf / w.nk * (T.ibz(w.at, grid) + slower * math.prod(grid) / (2 if aside else 6))
    # the ends, the way between them, and the pushes that show how the atom swings
    ends, way, pushes = (2 * 3, 12, 1.6 * 2) if learn else (2 * 9, 25 * between, 14)
    way *= alone if aside else alone**0.5
    return w.scf * (2 + PREPARED * (ends + slower * (way + pushes * alone * swing))) + last


def _dynamics(w):
    x = gpaw_dynamics.settings(w.p, S.to_dict(w.at))
    steps = 1000 * (x['picoseconds'] + x['settle']) / x['step']
    zero = S.zero_needed(w.at, x['repeat'], gpaw_dynamics.grid(w.p, x['repeat']))
    one = w.moved(x['repeat'], zero=zero)
    if x['learn']:  # the forces are learned after 20 to 60 calls
        return one * (1 + PREPARED * 40) + 0.0004 * len(w.at) * math.prod(x['repeat']) * steps
    return one * (1 + PREPARED * steps)


def _compared(goal, p, structure, extra):
    """[(structure, momenta)] of the other crystals of a run: what a slab, an interface or a defect is compared with, the faces of a crystal, and the
    free atoms or molecule that land on a surface. structure: of its own cell."""
    if goal == 'defect':
        others, hybrid = (extra.get('references') or {}).values(), bool(M.functional_of(p).get('hybrid'))
        return [(extra['host'], p['kpts']), *((x['structure'], element_grid(x, hybrid)) for x in others)]
    job = {'goal': goal, 'params': p, 'structure': structure, 'extra': extra}
    if goal == 'facets':
        return [(x[part], x[f'k{part}']) for x in facets.plan(structure, p) for part in ('bulk', 'slab')]
    if goal == 'adsorb':
        q = adsorption.parts(job)
        return [(q[name]['structure'], (1, 1, 1)) for name in ('free', 'pair') if q[name]]
    crystals = [extra[k] for k in ('bulk_reference', 'refA', 'refB') if k in extra]
    return [(x, reference_grid(job, x)) for x in crystals]


def _others(w, goal):
    """Seconds for these crystals."""
    return sum(w.of(*x).scf for x in _compared(goal, w.p, S.to_dict(w.at), w.extra))


def _slab(w):
    """With its long cell and two surfaces a slab takes twice the usual steps."""
    return _others(w, 'slab') + w.scf * (2 + w.rest * bool(w.o.get('relax')))


def _facets(w):
    """For every face a crystal cut that way and a slab of it."""
    crystals = [w.of(*x) for x in _compared('facets', w.p, S.to_dict(w.at), w.extra)]
    moves = bool(w.o.get('relax', True))
    return sum(
        bulk.scf + slab.scf * (2 + slab.rest * moves) for bulk, slab in zip(crystals[::2], crystals[1::2])
    )


def _adsorb(w):
    """The free guest, the clean surface, and the guest at every place, where it pulls the first layers along."""
    places, moves = len(w.extra['adsorb']['places']), bool(w.o.get('relax', True))
    return _others(w, 'adsorb') + w.scf * (2 + w.rest * moves + places * (1.5 + 1.5 * w.rest * moves))


def _stm(w):
    """The slab at rest, then the states around the Fermi energy at many momenta, each of them on a grid in the plane."""
    x = stm.plan(S.to_dict(w.at), w.p)
    points = T.ibz(w.at, x['dense'])
    t = w.scf * (2 + w.rest * bool(w.o.get('relax', True)))
    return t + w.basis(x['empty']) + points * (w.small + 1e-6 * w.npw * x['empty'])


def _interface(w):
    return _others(w, 'interface') + w.scf * (1.5 + w.rest * bool(w.o.get('relax')))


def _defect(w):
    """The perfect crystal, the defect in every charge, and the crystals of the atoms that came or went."""
    charges = {0, *map(int, w.extra.get('charges') or [0])}
    one = w.scf * (1 + w.rest * bool(w.o.get('relax')))
    return _others(w, 'defect') + len(charges) * one


def _optics(w):
    """Every empty band up to the highest energy."""
    volume, top, both = w.at.get_volume(), float(w.o.get('omegamax') or 60), 2 if w.soc else 1
    if w.o.get('nbands'):
        spare = both * int(w.o['nbands']) - w.filled
    else:
        spare = both * (states_below(volume, 12 + top) - states_below(volume, 12))
    spare = max(4, spare)
    each = 0.009 + (6e-10 if w.real else 1.35e-9) * (6.7 * (w.filled + spare)) ** 3
    points = T.ibz(w.at, w.mesh(0.05 if w.metal else 0.07))
    t = w.scf + 20 + 1.4 * w.basis(spare) + (2 if w.metal else 1) * each * points
    if w.o.get('momenta'):  # from every momentum to every other
        pairs = 2 * T.ibz_pairs(w.at, w.mesh(float(w.o.get('between') or (0.18 if w.metal else 0.26))))
        waves = volume * float(w.o.get('reach') or 8) ** 3 / (6 * math.pi**2)
        each = 9.2e-11 * (w.filled + 1.5 * w.metal) * (spare + w.metal) * w.npw * waves
        t += (2.8e-3 + each) * pairs
    return t


def _transport(w):
    """The mesh that finds the edges or the Fermi level, and then the states around each point of a coarser one."""
    points = T.ibz(w.at, w.mesh(gpaw_transport.START / BOHR))
    return w.scf + w.basis(w.spare) + w.small * T.ibz(w.at, w.mesh(0.06)) + (0.02 + 2.5 * w.small) * points


def _topology(w):
    """The mesh that finds the smallest gap, the parities, and about ten lines of momenta on each plane."""
    small = 0.001 + 1e-9 * (11.5 * (w.filled + 4)) ** 3
    each = small + 2e-8 * w.npw * w.filled**2  # with the states as plane waves, for the overlaps
    t = w.scf + w.basis(4) + small * (T.ibz(w.at, w.mesh(0.12)) + 250) + 8 * 7 * small
    if S.inversion_centre(w.at) is None or w.o.get('route') == 'both':
        long = np.linalg.norm(w.at.cell.reciprocal(), axis=1) * 2 * np.pi
        line = max(8, long.min() / float(w.o.get('spacing') or 0.15))
        t += (4 if S.vacuum_axis(w.at) is None else 1) * 10 * line * each
    return t


def _berry(w):
    """Exact states and their slopes at some momenta, then small matrices on a fine mesh around each."""
    flat = S.vacuum_axis(w.at)
    reach, step = (float(w.o.get(name) or usual[flat is not None]) for name, usual in BERRY.items())
    size = [1 if i == flat else n for i, n in enumerate(w.mesh(reach / BOHR))]
    centres = T.ibz(w.at, size)
    points = math.prod(math.ceil(n * reach / step) if n > 1 else 1 for n in size) / math.prod(size) * centres
    t = w.scf + w.basis(w.spare) + w.small * (T.ibz(w.at, w.mesh(0.06)) + 250) + 6 * w.small * centres
    return 8 + t + (1.5e-4 * points if w.soc else 0)


def _levels(w):
    """Ground state, bands and density of states."""
    basis, small = w.basis(w.spare), w.small
    t = w.scf + basis + small * (T.ibz(w.at, w.mesh(0.06)) + 250)
    if w.o.get('film'):
        t += 6 * (0.8 * w.scf + basis) + 41 * 80 * 2 * small
    return t


WORK = {
    'relax': _relax,
    'elastic': _elastic,
    'phonons': _phonons,
    'heat': _heat,
    'conduct': _conduct,
    'barrier': _barrier,
    'dynamics': _dynamics,
    'slab': _slab,
    'facets': _facets,
    'adsorb': _adsorb,
    'stm': _stm,
    'interface': _interface,
    'defect': _defect,
    'optics': _optics,
    'transport': _transport,
    'topology': _topology,
    'berry': _berry,
    'eos': lambda w: w.scf * 0.8 * int(w.o.get('npoints') or 7),
    'converge': lambda w: w.scf * 11,
}


def seconds(at, p, goal, npw, nk, ne, extra=None):
    """Seconds on one core. extra: of the job."""
    o = p.get('options') or {}
    if goal != 'bands' and o.get('film'):
        p = {**p, 'options': {**o, 'film': None}}  # a choice that only the bands have
    w = Work(at, p, npw, nk, ne, extra)
    t = WORK.get(goal, _levels)(w)
    if goal == 'bands' and p.get('soc'):  # one run gives the bands without the coupling as well
        t += seconds(at, {**p, 'soc': False, 'options': {**o, 'film': None}}, goal, npw, nk, ne)
    return t


# ---------------------------------------------------------------- memory


def _projectors(z):
    """Projectors of an atom in the PseudoDojo files. Those of aluminium and what follows have a d channel, even where no d state is filled."""
    return 5 if z < 3 else 13 if z in (8, 9) else 8 if z < 13 else 18 if z < 55 or z > 80 else 32


def _need(at, p, sizes, cores, grid, centre, cycles, n=1):
    """GB. sizes: (plane waves, electrons, momenta). grid: the momenta along each vector. centre: whether there is a centre of inversion. cycles:
    arrangements of the atoms whose states are kept. n: how often the crystal is repeated.

    The projectors of all momenta are kept while there is room (see planewave.scf.kept); the states of the last arrangement and, in single precision,
    those of up to eight arrangements; the vectors of every search that runs, or the matrix of a small crystal; the density and all that belongs to
    it. Real numbers take half: in a crystal with an inversion centre, there for all but the projectors, which have a column for the real and one for
    the imaginary part; and where all momenta are zero or at a face, there for all but the states."""
    npw, ne, nk = sizes
    nk *= 2 if p.get('spin') else 1  # a magnet has states and projectors for each direction of the spin
    parts, filled = (2, ne) if p.get('soc') else (1, ne / 2)
    single = 8e-9 * npw * nk
    projectors = single * n * sum(map(_projectors, at.numbers))
    projectors *= 3 if 3 * projectors < 1 else 1 if projectors < 1 else 0
    states = single * parts * 1.25 * filled
    states = 2 * states + min(1.5, cycles * states)
    processes = 0 if together(nk, cores, parts * npw * filled) else min(nk, cores)
    each = 24 * parts * npw if parts * npw < 1500 else 100 * parts * filled
    work = max(1, processes) * parts * npw * each * 1e-9
    if parts == 1 and centre:
        states, work = states / 2, work / 2
    elif parts == 1 and all(a <= 2 for a in grid):
        projectors, work = projectors / 2, work / 2
    # the factor is from runs of Si, MgO, GaAs, Al, Al2O3 and benzene, with up to 128 atoms
    return 0.3 + 0.08 * processes + 1.5 * (projectors + states + work + 4e-6 * npw)


def _beside(at, p, sizes, cores, structure, grid):
    """GB for a crystal that the cell `at` is compared with."""
    x = S.from_dict(structure)
    npw, ne = sizes[0] * x.get_volume() / at.get_volume(), sizes[1] * len(x) / len(at)
    return _need(x, p, (npw, ne, T.ibz(x, grid)), cores, grid, S.inversion_centre(x) is not None, 1)


def memory(job, at, sizes, by, cores):
    """GB. sizes: (plane waves, electrons, momenta) of the largest cell of the run, in which the crystal is repeated `by` times."""
    p, goal, n = job['params'], job['goal'], math.prod(by)
    cycles = 1 if goal in ('scf', 'bands', 'dos', 'optics', 'transport', 'topology', 'berry') else 8
    if goal == 'phonons':
        cycles = min(cycles, supercells.count(at, by))
    if goal != 'barrier':
        grid = [a / b for a, b in zip(p['kpts'], by)]
        most = _need(at, p, sizes, cores, grid, n == 1 and S.inversion_centre(at) is not None, cycles, n)
        if goal in COMPARED:  # a small crystal with many momenta can need more than the cell itself
            others = _compared(goal, p, job['structure'], job['extra'])
            most = max(most, *(_beside(at, p, sizes, cores, *x) for x in others))
        return most
    # nothing is left of the symmetry when an atom is pushed on the way, and little on the denser grid
    npw, ne, _ = sizes
    most = _need(at, p, (npw, ne, S.distinct(p['kpts'], True)), cores, p['kpts'], False, cycles)
    if (p.get('options') or {}).get('dense') == 'never' or p.get('smearing', 0) < 0.05:
        return most
    dense = gpaw_barrier.dense_grid(job)
    return max(most, _need(at, p, (npw, ne, math.prod(dense) / 6), cores, dense, False, cycles))
