"""How long a run takes and how much memory it needs, before it starts: good to a factor of about 3, see speed/calibrate.py.

The unit is one self-consistent run of the cell. Every question has a function here that says how many of these, and what else, it needs. The
built-in engine has laws of its own (estimates_builtin.py)."""

import functools
import math
import os

import numpy as np

from . import (
    ROOT,
    advisor,
    conduct,
    estimates_builtin,
    facets,
    heat,
    own_calculations,
    own_hamiltonians,
    stability,
    stm,
)
from . import methods as M
from . import structures as S
from . import tools as T
from .engines import (
    gpaw_barrier,
    gpaw_conduct,
    gpaw_dots,
    gpaw_dynamics,
    gpaw_goals,
    gpaw_gw,
    gpaw_heat,
    gpaw_magnetic,
    gpaw_migdal,
    gpaw_plasmon,
    gpaw_transport,
    heat_flow,
    qe_coupling,
    qe_input,
    supercells,
)
from .engines.gpaw_excited import states_below
from .files import data, read_json
from .planewave.team import together

VALENCE = data('valence')  # electrons per atom in the GPAW datasets
VALENCE_PSEUDO = data('valence_pseudo')  # the same in the files of PseudoDojo, for the other programs
COST = read_json(os.path.join(ROOT, 'data', 'cost.json'), {})
# Time per k-point and step: a * bands * waves * log2(waves) + b * bands^2 * waves (both ns) + c (s)
STEP = {'a': 80.0, 'b': 15.0, 'c': 0.015, 'steps': 10}
START = {'gpaw': 4.0, 'qe': 1.5, 'abinit': 1.5, 'builtin': 1.0}  # loading the program and the datasets, s
KERNEL = 0.055  # see kernel_response(): silicon with four van der Waals functionals
# Part of a cycle that is left when it starts from the density of the last arrangement of the atoms
AGAIN = 0.6


def electrons(at, engine='gpaw'):
    """Electrons per cell that a program computes."""
    table = VALENCE if engine == 'gpaw' else VALENCE_PSEUDO
    return sum(table.get(e, VALENCE.get(e, 10)) for e in at.get_chemical_symbols())


def momenta(at, p):
    """How many k-points a run treats. Quantum ESPRESSO uses no symmetry with functionals of the kinetic energy (engines/qe.py)."""
    if len(at) >= 500 or (p.get('engine') == 'qe' and M.kinetic(p)):
        return max(1, math.ceil(np.prod(p['kpts']) / 2))
    return T.ibz(at, p['kpts'])


def size(at, p):
    """Plane waves per k-point, bands, irreducible k-points and electrons of a plane-wave run."""
    ne = electrons(at, p.get('engine', 'gpaw'))
    return states_below(at.get_volume(), float(p['ecut'])), max(4, int(ne / 2 * 1.2) + 4), momenta(at, p), ne


def step_time(engine, npw, nb):
    """Seconds one k-point takes in one step of the electron cycle on one core."""
    c = {**STEP, **COST.get(engine if engine in COST else 'gpaw', {})}
    return (c['a'] * nb * npw * math.log2(max(npw, 2)) + c['b'] * nb * nb * npw) * 1e-9 + c['c']


def functional_cost(p):
    """How much longer one step of the electron cycle takes than with PBE."""
    f = M.functional_of(p)
    slower = 1
    if f['id'] == 'TB09' and p['engine'] == 'gpaw':  # the older code inside GPAW, and more steps
        slower = 4
    if f.get('hybrid') and p['engine'] == 'qe':
        # every k-point with every momentum of the exchange; the table is for 4 x 4 x 4
        slower = max(0.05, np.prod((p.get('options') or {}).get('nq') or p['kpts']) / 64)
    return float(f.get('cost') or 1) * slower


class Work:
    """One run, with the times of the pieces that it is made of. Seconds on one core.

    at: the crystal. p, o: settings and options. npw, nb, nk, ne: see size(). scf: one self-consistent run of the cell."""

    def __init__(self, job, at, npw, nb, nk, ne):
        self.job, self.at, self.p, self.o = job, at, job['params'], job['params'].get('options') or {}
        self.npw, self.nb, self.nk, self.ne, self.na = npw, nb, nk, ne, len(at)
        self.engine, self.goal = self.p['engine'], job['goal']
        self.steps = {**STEP, **COST.get(self.engine if self.engine in COST else 'gpaw', {})}['steps']
        self.spin, self.cost = 2 if self.p.get('spin') else 1, functional_cost(self.p)
        self.points = int(np.prod(self.p['kpts']))
        self.filled = max(1, ne // 2)
        self.scf = self.solve(nk)

    def solve(self, k, n=None, b=None, m=None):
        """An electron cycle with k momenta, n plane waves, b bands and m steps."""
        time = step_time(self.engine, n or self.npw, b or self.nb)
        return self.cost * self.spin * k * (m or self.steps) * time

    def states(self, k, n=None, b=None, m=None):
        """States in a potential that no longer changes. Only hybrids still pay for their functional."""
        return self.solve(k, n, b, m) / (1 if M.functional_of(self.p).get('hybrid') else self.cost)

    def repeated(self, cell):
        """A cycle of a supercell in which one atom has moved, for every such arrangement that the vibrations need."""
        n = math.prod(cell)
        k = math.prod(math.ceil(a / b) for a, b in zip(self.p['kpts'], cell))
        return supercells.count(self.at, cell) * self.solve(max(1, k // 4), n * self.npw, n * self.nb)

    def relaxing(self, steps):
        """Cycles while atoms move, if they move at all."""
        return AGAIN * steps if self.o.get('relax', True) else 0


# ---------------------------------------------------------------- one function for each question


def _relax(w):
    first = 0
    if w.p.get('relax_cell') and w.engine == 'gpaw':
        # the stress at this cutoff and at a much higher one, see engines/gpaw_pieces.py
        first = w.scf + w.solve(w.nk, w.npw * 3.3)
    if w.engine == 'gpaw':
        steps = min(12, 3 + 0.1 * w.na) if gpaw_goals.learns(w.job) else min(20, 6 + 0.1 * w.na)
    else:
        steps = min(30, 5 + 0.5 * w.na)
    return first + w.scf * (1 + AGAIN * steps)


def _bands(w):
    return w.scf + w.states(int(w.o.get('npoints') or 120), b=w.nb + 8) + 5 * w.states(w.nk)


def _dos(w):
    empty = M.empty_bands(w.job['structure'], float(w.o.get('emax') or 10))
    return (1 if w.engine == 'gpaw' else 0.3) * w.scf + w.states(w.nk, b=w.nb + empty)


def _elastic(w):
    few = w.at.cell.angles().round(1).tolist().count(90.0) >= 3 or w.na <= 2
    return w.scf * (8 if few else 12)


def _phonons(w):
    return w.repeated([int(v) for v in w.o.get('supercell') or [2, 2, 2]])


def _heat(w):
    x = gpaw_heat.plan(w.p, w.job['structure'], w.o)
    shaken = len(x['shaken'])
    moves = 1 + AGAIN * (8 if x['shape'] else 4 if x['inner'] else 0)
    return w.scf * moves * (len(heat.SIZES) + shaken) + shaken * w.repeated(x['supercell'])


def _conduct(w):
    x = gpaw_conduct.plan(w.p, w.job['structure'], w.o)
    rest = w.scf * (1 + AGAIN * 6) if x['inner'] else 0
    m = math.prod(x['shaken'])
    return rest + w.repeated(x['supercell']) + x['snapshots'] * w.solve(x['points'], m * w.npw, m * w.nb)


def collisions(at, o, cores):
    """Seconds that engines/heat_flow.py takes for the flow of heat: mesh after mesh, until the answer settles or its time is over. From crystals with
    one to six atoms in the cell and 12 to 48 turns, meshes of 112 to 2197 momenta."""
    far, minutes = float(o.get('reach') or conduct.reach(at)), float(o.get('minutes') or conduct.MINUTES)
    return _collisions(S.key(at), far, minutes, cores)


@functools.lru_cache(maxsize=512)
def _collisions(crystal, far, minutes, cores):
    at, limit = S.of_key(crystal), 60 * minutes
    near, modes = conduct.close_triples(at, far), 3 * len(at)
    turns, cores = len(S.rotations(at)), cores / (1 + 0.1 * (cores - 1))
    spent, seen, faces = 0.0, None, 1.0
    for n, length in enumerate(heat_flow.LENGTHS[:-1]):  # few crystals need the last one
        mesh = [max(1, round(float(b * length))) for b in np.linalg.norm(at.cell.reciprocal(), axis=1)]
        if mesh == seen:
            continue
        seen, points = mesh, math.prod(mesh)
        # of the momenta one in every so many turns is computed, and more on the faces between them, which some turns leave where they are
        if points < 3000:
            some = T.ibz(at, mesh)
            faces = (some - points / turns) / points ** (2 / 3)
        else:
            some = points / turns + faces * points ** (2 / 3)
        t = some * (points * (3.2e-8 * near + 4e-8 * modes**3 + 9e-6) + 6e-5 * modes**2)
        # the exact solution, until its ratio to the simple one is known
        size = 3 * modes * some
        if n < 3 and size**2 * 8 * len(heat_flow.T) < heat_flow.MEMORY:
            t += 4.8e-6 * size**2 + 8e-9 * size**3
            t += some * modes * (2.2e-8 * points * modes * turns + 5e-3)
        if spent and spent + t / cores > limit:
            break
        spent += t / cores
    return spent


def _stm(w):
    x = stm.plan(w.job['structure'], w.p)
    n, b, k, _ = size(S.from_dict(x['slab']), dict(w.p, kpts=x['dense']))
    return (1 + w.relaxing(10)) * w.scf + w.states(k, n, b + x['empty'])


def _adsorb(w):
    # the guest pulls the first layers along, which takes more steps than a clean surface needs. A moment on it settles slowly: H on graphene took
    # two (GPAW) and three times (Quantum ESPRESSO) as long as counted without that
    places, slow = len(w.job['extra']['adsorb']['places']), 2 if w.spin == 2 else 1
    return w.scf * (slow * places * (1 + w.relaxing(15)) + 1 + w.relaxing(6))


def _ribbon(w):
    three = bool(w.o.get('edge_moments')) and not w.p.get('spin')  # arrangements of the moments
    both = 2 if three else 1  # directions of the spin
    line = w.states(int(w.o.get('npoints') or 61), b=w.nb + 10, m=8) * both
    last = (2 * both + 1) if three else 1
    return w.scf * (1.2 + w.relaxing(12) * both + last) + line


def _dots(w):
    way, info = gpaw_dots.plan(w.job), w.job['extra']['info']
    crystal = S.from_dict(w.job['extra']['crystal'])
    n, b, k, _ = size(crystal, dict(w.p, kpts=gpaw_dots.crystal_grid(crystal, w.p)))
    # atomic orbitals: the grid of the density, then the matrices of all orbitals, 13 for an atom with p electrons and 5 for hydrogen
    orbitals = sum(5 if z == 1 else 13 for z in w.at.numbers)
    cheap = w.cost * w.spin * w.nk * (0.016 * w.at.get_volume() + 2.5e-8 * orbitals**3)
    line = int(w.o.get('npoints') or 30) if info['film'] != 'single' else 0
    if way['levels'] == 'orbitals':
        levels, line = cheap, line * 5e-8 * orbitals**3 * w.spin
    else:
        levels, line = 1.2 * w.scf, w.states(line, b=w.nb + way['empty'], m=8) if line else 0
    move = cheap if way['relax'] == 'orbitals' else w.scf
    moves = AGAIN * min(12, 3 + 0.1 * w.na) if way['relax'] else 0
    # momenta of the crystal: some to find the ends of its bands, and those in directions that differ, on seven spheres around both edges
    ends = 2 if M.functional_of(w.p).get('hybrid') else 60
    turns = len(S.rotations(crystal))
    around = 14 * min(26 / min(2, turns), 4 + 50 / turns)
    bulk = w.solve(k, n, b) + w.states(ends + around, n, b + 4, m=8)
    return bulk + (1 + moves) * move + levels + line + _dot_steps(w, way['far'])


def _dot_steps(w, high):
    """What dark matter does to a dot, at 468 momenta: the waves on a grid for 11/Angstrom, every filled level times every one of the `high` empty."""
    if not high:
        return 0
    low = min(w.ne / 2, 2 * w.na)
    # with spin-orbit coupling every level is a mixture of all of them
    pairs = (low + high) ** 2 if w.p.get('soc') else w.spin * low * high
    return 468 * 8 * w.at.get_volume() * (11 / math.pi) ** 3 * pairs / 3e10


def _defect(w):
    charges = len((w.job.get('extra') or {}).get('charges') or [0, 1])
    return w.scf * 1.8 * (1 + charges * (4 if w.o.get('relax') else 1))


def _optics(w):
    many = 6 * w.na + 20
    response = response_time(w.npw, w.filled, many, w.points / 4, w.p['ecut'], 10, 450)
    return w.scf + w.states(w.nk, b=many, m=8) + response


def _response(w):
    """TDDFT and plasmons: all bands up to an energy, then the answer at every momentum."""
    if w.engine != 'gpaw':
        return _lanczos(w)
    o, volume = w.o, w.at.get_volume()
    molecule = advisor.character(w.at)[0] == 'molecule'
    many = w.filled + states_below(volume, float(o.get('empty_energy') or (25 if molecule else 60)))
    nq = w.nk if o.get('momenta') else 1
    if w.goal == 'plasmon':
        nq = 1 + sum(n // 2 for _, _, n in gpaw_plasmon.plan(w.p, w.job['structure'], o))
    cut = float(o.get('ecut_resp') or 60)
    t = w.scf + w.states(w.nk, b=many, m=6 if many < 0.2 * w.npw else 3)
    t += response_time(w.npw, w.filled, many, w.points / 3, w.p['ecut'], cut, 400, nq)
    if 'BSE' in (o.get('kernels') or []):
        v, c = int(o.get('bse_valence') or 4), int(o.get('bse_conduction') or 4)
        # every k-point attracts every other one (measured on LiF and GaN), then the matrix is diagonalised
        t += 3.7e-5 * w.points**2 * (v**2 + c**2) * volume + 3e-9 * (w.points * v * c) ** 3
    return t


def _lanczos(w):
    runs = len(w.o.get('q_list') or [1, 2, 3]) * len(w.o.get('kernels') or ['ALDA'])
    return w.scf + runs * w.solve(8 * w.nk, m=int(w.o.get('lanczos') or 600) / 30)


def _dfpt(w):
    nq = T.ibz(w.at, w.o.get('qgrid') or [2, 2, 2])
    return w.scf + nq * min(3 * w.na, 6) * (w.solve(3 * w.nk, m=8) + kernel_response(w.p, w.npw))


def _tc(w):
    fine, q = qe_coupling.plan(w.p)[1:]
    each = w.solve(4 * w.nk, m=8) + kernel_response(w.p, w.npw)
    return w.scf + w.solve(T.ibz(w.at, fine)) + T.ibz(w.at, q) * min(3 * w.na, 9) * each


def _wannier(w):
    return w.scf + w.states(w.points, b=2 * w.nb, m=8) * 1.5


def _gw(w):
    line = w.states(int(w.o.get('npoints') or 120), b=w.nb + 8)
    return w.scf + gpaw_gw.seconds(w.at, w.p, w.npw, w.filled, w.nk) + line


def _migdal(w):
    return w.scf + gpaw_migdal.seconds(w.at, w.p, w.npw, w.filled, w.nk)


def _transport(w):
    return w.scf + gpaw_transport.seconds(w.at, w.p, w.npw, w.nk)


def _barrier(w):
    between, aside, swing, learn = gpaw_barrier.defaults(w.job)
    again = AGAIN * w.scf
    alone = max(1, w.points // 2) / w.nk  # k-points without symmetry
    grid, last = gpaw_barrier.dense_grid(w.job), 0
    if w.o.get('dense') != 'never' and grid != list(w.p['kpts']) and w.p.get('smearing', 0) >= 0.05:
        # a metal: bands on a denser grid at the start (all symmetries) and on the pass (few), which take a third of the steps of a whole run
        few = T.ibz(w.at, grid) + math.prod(grid) // (2 if aside else 6)
        last = 2 * w.scf + w.states(few, m=w.steps / 3)
    on_the_way = alone if aside else 1
    if learn:  # some three questions at each end, a dozen along the way, one for each swing
        path, swings = (1 + 11 * AGAIN) * w.scf * on_the_way, 2 * 1.6 * w.scf * alone
        return 2 * w.scf + 2 * 2 * again + path + swings * swing + last
    path, swings = between * 25 * again * on_the_way, 14 * again * alone
    return 2 * w.scf + 2 * 8 * again + path + swings * swing + last


def _dynamics(w):
    x = gpaw_dynamics.settings(w.p, w.job['structure'])
    n, steps = math.prod(x['repeat']), 1000 * (x['picoseconds'] + x['settle']) / x['step']
    k = gpaw_dynamics.grid(w.p, x['repeat'])
    one = w.solve(S.distinct(k, S.zero_needed(w.at, x['repeat'], k)), n * w.npw, n * w.nb)
    if x['learn']:  # the forces are learned after 20 to 60 calls
        return one * (1 + AGAIN * 40) + 0.0004 * n * w.na * steps
    return one * (1 + AGAIN * steps)


def _magnetic(w):
    t = 0
    for crystal, k, orders in gpaw_magnetic.cases(w.job['structure'], w.p):
        for x in orders:
            # moments up and down count as different atoms: that is the symmetry that is left
            two = crystal.copy()
            two.numbers[np.array(x['spins']) < 0] += 1
            m, b, q, _ = size(two, dict(w.p, kpts=k))
            t += 1.5 * w.solve(q, m, b)
    return t


def _stability(w):
    t = 0
    for x in stability.phases(w.job['structure'], w.p, w.job.get('material_id'))[0]:
        ways = 2 if x.get('moments') else 1
        again = 6 if w.o.get('relax') else 2.5 if x['gas'] else 1  # while atoms move
        m, b, q, _ = size(S.from_dict(x['structure']), dict(w.p, kpts=x['kpts'], spin=ways == 2))
        t += 1 + again * ways / w.spin * w.solve(q, m, b)
    return t


def _facets(w):
    t = 0
    for x in facets.plan(w.job['structure'], w.p):
        for part, k in (('bulk', x['kbulk']), ('slab', x['kslab'])):
            m, b, q, _ = size(S.from_dict(x[part]), dict(w.p, kpts=k))
            t += (1 + w.relaxing(8) * (part == 'slab')) * w.solve(q, m, b)
    return t


def _topology(w):
    t = 1.5 * w.scf
    if S.inversion_centre(w.at) is None or w.o.get('route') in ('flow', 'both'):
        b = 2 * np.pi * np.linalg.norm(np.linalg.inv(w.at.cell[:]), axis=0)
        line = max(8, b.min() / float(w.o.get('spacing') or 0.15))
        planes = 1 if S.vacuum_axis(w.at) is not None else 4
        t += planes * 10 * w.states(line, b=w.nb + 20, m=1.2 * w.steps)
    return t


CYCLES = {'scf': 1, 'converge': 9, 'eos': 7, 'slab': 2, 'interface': 1.4}  # questions that need nothing else
WORK = {
    'relax': _relax,
    'bands': _bands,
    'dos': _dos,
    'elastic': _elastic,
    'phonons': _phonons,
    'heat': _heat,
    'conduct': _conduct,
    'stm': _stm,
    'adsorb': _adsorb,
    'ribbon': _ribbon,
    'dots': _dots,
    'defect': _defect,
    'optics': _optics,
    'tddft': _response,
    'plasmon': _response,
    'dfpt': _dfpt,
    'tc': _tc,
    **dict.fromkeys(M.WANNIER, _wannier),
    'gw': _gw,
    'migdal': _migdal,
    'transport': _transport,
    'barrier': _barrier,
    'dynamics': _dynamics,
    'magnetic': _magnetic,
    'stability': _stability,
    'facets': _facets,
    'topology': _topology,
}


def workload(job, at, npw, nb, nk, ne):
    """Seconds on one core."""
    goal = job['goal']
    if job['params']['engine'] == 'builtin':
        return estimates_builtin.seconds(at, job['params'], goal, npw, nk, ne, job.get('extra'))
    w = Work(job, at, npw, nb, nk, ne)
    if goal in WORK:
        return WORK[goal](w)
    return w.scf * (CYCLES[goal] if goal in CYCLES else M.goal(goal).get('runs', 1))


# ---------------------------------------------------------------- pieces that several questions share


def response_time(npw, nv, nb, nk, ecut, response_ecut, nw, nq=1):
    """Seconds for the density response chi_0(q, w): sum over pairs of bands, then the transform to real frequencies."""
    ng = npw * (response_ecut / ecut) ** 1.5
    pairs = nk * nv * max(1, nb - nv)
    ns = pairs * (100 * npw * math.log2(max(npw, 2)) + 2.0 * ng * ng) + 1.2 * nw * nw * ng * ng
    return nq * ns * 1e-9


def kernel_response(p, npw):
    """Seconds in which ph.x follows the van der Waals kernel for one displacement. It does not depend on k-points or bands."""
    return KERNEL * npw if str(M.functional_of(p).get('qe') or '').startswith('vdw') else 0


# ---------------------------------------------------------------- the whole run


@functools.lru_cache(maxsize=512)
def _most_momenta(crystal, by, grid):
    """Of all supercells with one atom displaced, as many as phonopy asks for."""
    cell, moves = supercells.displaced(S.to_dict(S.of_key(crystal)), by, 0.02)
    return max(T.ibz(S.from_dict(supercells.moved(cell, x)), grid) for x in moves)


def largest_cell(job, at):
    """(how often the crystal is repeated in the largest cell of a run, the number of momenta there)."""
    p, g, o = job['params'], job['goal'], job['params'].get('options') or {}
    by = [1, 1, 1]
    if g == 'phonons' and p['engine'] in ('gpaw', 'builtin'):  # Quantum ESPRESSO needs no larger cell
        by = o.get('supercell') or [2, 2, 2]
    elif g == 'heat':
        by = gpaw_heat.plan(p, job['structure'], o)['supercell']
    elif g == 'conduct':
        x = gpaw_conduct.plan(p, job['structure'], o)
        by = max(x['supercell'], x['shaken'], key=math.prod)
    elif g == 'dynamics':
        by = gpaw_dynamics.settings(p, job['structure'])['repeat']
    by = [int(x) for x in by]
    if by == [1, 1, 1]:
        return by, momenta(at, p)
    grid = [max(1, math.ceil(k / x - 1e-9)) for k, x in zip(p['kpts'], by)]
    if g == 'phonons' and math.prod(by) * len(at) < 500:
        try:
            return by, _most_momenta(S.key(at), tuple(by), tuple(grid))
        except ImportError:
            pass
    # atoms that move freely leave no symmetry but that of k and -k
    return by, (math.prod(grid) + math.prod(1 if v % 2 else 2 for v in grid)) // 2


def memory(job, at, npw, nb, ne, cores):
    """Largest memory of a run (GB). npw, nb, ne: of the crystal, see size(). Where atoms move in a larger cell, that one counts."""
    p = job['params']
    by, nk = largest_cell(job, at)
    n = math.prod(by)
    npw, nb, ne = n * npw, n * nb, n * ne
    if p['engine'] == 'builtin':
        return estimates_builtin.memory(job, at, (npw, ne, nk), by, cores)
    states = nk * (2 if p.get('spin') else 1) * nb * npw * 16 / 1e9
    return (2.5 * states + 0.35 * cores) * (3 if M.functional_of(p).get('hybrid') else 1)


def speedup(job, at, npw, nk, ne, cores):
    """How many times faster a run is on so many cores."""
    engine, lost = job['params']['engine'], 0.08
    if engine == 'gpaw':
        cores = min(cores, max(nk, 2))
    elif engine == 'builtin':
        by, points = largest_cell(job, at)
        # threads that share the work on one momentum after the other, or processes for all of them
        lost = 0.3 if together(points, cores, math.prod(by) ** 2 * npw * ne / 2) else 0.14
    return cores / (1 + lost * (cores - 1))


def estimate(job, cores=None):
    """Rough wall time (s) and memory (GB): good to a factor of about 3, see speed/calibrate.py."""
    if job['goal'] == own_hamiltonians.GOAL:
        return own_hamiltonians.estimate(job)
    if job.get('engine') == own_calculations.ENGINE:
        return own_calculations.estimate(job)
    at, p = S.from_dict(job['structure']), job['params']
    engine = p['engine']
    npw, nb, nk, ne = size(at, p)
    if engine == 'qe' and qe_input.real_waves(job):
        npw /= 2
    c = max(1, int(cores or job.get('cores') or 1))
    t = workload(job, at, npw, nb, nk, ne)
    if p.get('soc'):
        # Quantum ESPRESSO solves for states of two components, GPAW adds the coupling afterwards; estimates_builtin knows about it
        t *= {'qe': COST.get('qe', {}).get('spinor', [8])[0], 'builtin': 1.0}.get(engine, 1.3)
    if p.get('careful') and engine != 'builtin':
        t *= 1.5  # 1.1 to 2.3 times as many steps for Si, Al and Fe
    sec = START.get(engine, 4.0) + t / speedup(job, at, npw, nk, ne, c)
    if job['goal'] == 'conduct':
        sec += collisions(at, p.get('options') or {}, c)
    mem = memory(job, at, npw, nb, ne, c)
    if job['goal'] == 'relax' and p.get('relax_cell') and engine == 'gpaw':
        mem *= 3.3  # one calculation with a much higher cutoff
    if job['goal'] == 'gw':
        mem += gpaw_gw.memory(at, p, npw, nk, c)
    return {
        'seconds': sec,
        'memory_GB': mem,
        'plane_waves': int(npw),
        'bands': int(nb),
        'k_points': int(nk),
        'electrons': int(ne),
        'low': sec / 3,
        'high': sec * 3,
    }
