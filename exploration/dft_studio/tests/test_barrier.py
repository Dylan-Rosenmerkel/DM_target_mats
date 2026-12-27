"""Hops of atoms: the moves a crystal offers, the search for the pass with fast models of the forces, and the rate against textbook formulas."""

import math
from types import SimpleNamespace

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, graphene, minimize_rotation_and_translation, molecule
from ase.calculators.calculator import Calculator
from ase.calculators.emt import EMT
from ase.calculators.singlepoint import SinglePointCalculator
from ase.constraints import FixAtoms
from ase.mep import NEB
from ase.mep.neb import NEBOptimizer
from ase.optimize import BFGS
from scipy.optimize import brentq
from scipy.special import expit

from studio import barrier as b
from studio import structures as S
from studio.engines import gpaw_barrier, gpaw_pieces, learned_search

KB = 8.617333262e-5


def record(E, slope=None, **more):
    n = len(E)
    return {
        's': np.linspace(0, 2, n).tolist(),
        'E': list(E),
        'slope': slope or [0.0] * n,
        'climbed': int(np.argmax(E)),
        'kind': 'vacancy',
        'equal': True,
        **more,
    }


# ---------------------------------------------------------------- the moves
@pytest.mark.parametrize(
    'at, length, count',
    [
        (bulk('Al', cubic=True), 4.05 / math.sqrt(2), 12),
        (bulk('W', cubic=True), 3.16 * math.sqrt(3) / 2, 8),
        (bulk('Si', cubic=True), 5.43 * math.sqrt(3) / 4, 4),
    ],
)
def test_nearest_hop_of_a_vacancy(at, length, count):
    cell, x, k, L = b.hop(at, {'kind': 'vacancy', 'index': 0})
    assert L[0]['length'] == pytest.approx(length, abs=0.01)
    assert L[0]['count'] == count == len(x['vectors'])
    assert x['equal'] and len(k) == 3
    # one atom moves, and it ends exactly where the other one was taken out
    ((i, step),) = x['moves'].items()
    end = cell.positions[int(i)] + step
    whole = S.supercell(at, x['n'])

    def nearest(crystal):
        f = np.linalg.solve(whole.cell[:].T, (crystal.positions - end).T).T
        return np.linalg.norm((f - np.round(f)) @ whole.cell[:], axis=1).min()

    assert nearest(whole) < 1e-6 and nearest(cell) > 0.95 * length


def test_extra_atom_in_silicon():
    """Lithium sits in the tetrahedral holes; each has four like it at the distance of a silicon bond."""
    si = bulk('Si', cubic=True)
    cell, x, _, L = b.hop(si, {'kind': 'interstitial', 'element': 'Li', 'pos': [0.5, 0.5, 0.5]})
    assert cell.symbols[-1] == 'Li' and list(x['moves']) == [str(len(cell) - 1)]
    assert L[0]['length'] == pytest.approx(5.43 * math.sqrt(3) / 4, abs=0.01) and L[0]['count'] == 4


def test_unknown_kind_is_refused():
    with pytest.raises(ValueError, match='kind'):
        b.hop(bulk('Al', cubic=True), {'kind': 'sideways'})


def test_umbrella():
    """Ammonia turns inside out: the end has the same shape, and N has changed sides."""
    a, x, k, _ = b.inside_out(molecule('NH3', vacuum=5, pbc=True))
    end = a.positions.copy()
    for i, v in x['moves'].items():
        end[int(i)] += v
    assert k == [1, 1, 1] and x['molecule'] and x['equal']
    d = [np.linalg.norm(p[:, None] - p[None], axis=2) for p in (a.positions, end)]
    assert np.allclose(*d, atol=1e-8)
    side = [np.linalg.det(p[1:] - p[0]) for p in (a.positions, end)]
    assert side[0] == pytest.approx(-side[1]) and abs(side[0]) > 0.1
    with pytest.raises(ValueError, match='flat'):
        b.inside_out(molecule('C6H6', vacuum=5, pbc=True))


def test_own_ends():
    """Every atom goes to the nearest free place of its element, also through the wall of the cell and when the list is in another order."""
    a = bulk('Al', cubic=True) * 2
    del a[0]
    c = a.copy()
    c.positions[5] += [0.3, 0, 0]
    c.wrap()
    c = c[np.random.default_rng(1).permutation(len(c))]
    _, x, _, _ = b.ends(a, c)
    assert list(x['moves']) == ['5'] and np.allclose(x['moves']['5'], [0.3, 0, 0], atol=1e-6)
    with pytest.raises(ValueError, match='same atoms'):
        b.ends(a, a[1:])
    with pytest.raises(ValueError, match='the same'):
        b.ends(a, a.copy())


def test_film_moves_the_right_atoms():
    """The drawing repeats atoms on the cell walls. Only the atom that hops may move, and its way stands in the middle."""
    cell, x, _, _ = b.hop(bulk('NaCl', 'rocksalt', a=5.64, cubic=True), {'kind': 'vacancy', 'index': 0})
    f = b.film(cell, b.frames(cell, x['moves']), [int(i) for i in x['moves']])
    off = np.array(f['off'])
    assert off.shape[1] == len(f['view']['atoms']) and len(f['movers']) == 1
    m = f['movers'][0]
    assert f['view']['atoms'][m][0] == 'Na'
    assert np.linalg.norm(off[-1, m]) == pytest.approx(x['length'], abs=1e-3)
    assert np.abs(np.delete(off, m, axis=1)).max() == 0
    way = np.array(f['view']['atoms'][m][1:], float) + off[:, m]
    assert np.allclose(way.mean(axis=0), cell.cell[:].sum(axis=0) / 2, atol=1e-3)


# ---------------------------------------------------------------- the search, with the script that GPAW runs
def symmetries(at, magmoms=None):
    """The identity alone, in the form of GPAW's list of symmetries."""
    return SimpleNamespace(
        rotation_scc=[np.eye(3, dtype=int)], translation_sc=[np.zeros(3)], atommap_sa=[np.arange(len(at))]
    )


def functions(text, **known):
    """What the text of a job defines, with the helpers that every job has."""
    space = {'np': np, 'brentq': brentq, 'expit': expit, **known}
    start = gpaw_pieces.COMMON.index('def eigenvalues(')
    exec(gpaw_pieces.COMMON[start : gpaw_pieces.COMMON.index('def ', start + 4)] + text, space)
    return space


def search(at, moves, model, learn=False, **settings):
    """Runs the script of the job with a fast model of the forces in place of GPAW."""
    out = {}

    def attach(x, kpts=None, **_):
        x.calc = model(kpts=kpts) if kpts else model()
        x.calc.dft = SimpleNamespace(ibzwfs=SimpleNamespace(ibz=SimpleNamespace(symmetries=symmetries(x))))
        return x.calc

    def downhill(x, fmax, steps, log, at=None):
        return BFGS(x, logfile=None).run(fmax=fmax, steps=steps)

    space = {
        'np': np,
        'atoms': at.copy(),
        'attach': attach,
        'downhill': downhill,
        'progress': lambda *a: None,
        'is_metal': lambda calc: True,
        'save': lambda **k: out.update(k),
        'RESULTS': out,
        'SinglePointCalculator': SinglePointCalculator,
        'minimize_rotation_and_translation': minimize_rotation_and_translation,
        'NEB': NEB,
        'NEBOptimizer': NEBOptimizer,
        'create_symmetries_object': symmetries,
        'broadcast': lambda x, _: x,
        'world': SimpleNamespace(rank=0),
        'Search': learned_search.Search,
        'even': learned_search.even,
        'largest': learned_search.largest,
        'MOVES': {int(i): v for i, v in moves.items()},
        'CHARGE': 0,
        'PICTURES': 5,
        'STEPS': 60,
        'ASIDE': True,
        'FMAX': 0.02,
        'SPIN': False,
        'SMEARING': 0.1,
        'MOLECULE': False,
        'SHAKE': True,
        'KPTS': (3, 3, 3),
        'DENSE': (3, 3, 3),
        'METALS_ONLY': True,
        'SETTINGS': {'kind': 'vacancy', 'equal': True},
        **settings,
    }
    space |= functions('')
    g = gpaw_barrier
    tools = gpaw_pieces.QUESTIONS + gpaw_pieces.TIDY if learn else ''
    exec(tools + g.search(learn, space['SHAKE'], g.SHARED) + g.RISE + g.DENSER, space)
    return out


class Valley(Calculator):
    """One atom in a bent valley with uneven ends at x = -1 and 1. The pass lies exactly at x = 0.3, 0.98865 eV above the start."""

    implemented_properties = ['energy', 'forces']

    def calculate(self, atoms=None, properties=('energy',), system_changes=('positions',)):
        super().calculate(atoms, properties, system_changes)
        x, y, z = atoms.positions[0]
        off = y - 0.4 * (1 - x**2)  # from the bottom of the valley
        energy = 0.5 * (x**2 - 1) ** 2 + 0.6 * (x - x**3 / 3) + 2 * (off**2 + z**2)
        force = [-(x**2 - 1) * (2 * x - 0.6) - 4 * off * 0.8 * x, -4 * off, -4 * z]
        self.results = {'energy': energy, 'forces': np.array([force])}


def test_a_search_that_runs_out_of_steps_says_so(tmp_path, monkeypatch):
    """ASE's optimizer of the chain reports success when its steps are used up."""
    monkeypatch.chdir(tmp_path)
    at = Atoms('Cu', positions=[[-1, 0, 0]], cell=[8, 8, 8], pbc=True)
    r = search(at, {0: [2, 0, 0]}, Valley, STEPS=1)
    assert r['barrier']['residual'] > 0.03
    assert r['settled'] is False


@pytest.mark.parametrize('pictures', [1, 3, 5])
def test_an_uneven_pass_is_reached(pictures, tmp_path, monkeypatch):
    """No picture starts near the pass, so the highest one must climb there. ASE does not look at its force when it decides to stop."""
    monkeypatch.chdir(tmp_path)
    at = Atoms('Cu', positions=[[-1, 0, 0]], cell=[8, 8, 8], pbc=True)
    r = search(at, {0: [2, 0, 0]}, Valley, PICTURES=pictures)
    x = r['barrier']
    top = np.array(x['positions'][x['climbed']])
    assert r['settled'] and np.linalg.norm(top[0] - [0.3, 0.364, 0]) < 0.02
    assert max(x['E']) == pytest.approx(0.98865, abs=5e-4) and x['E'][-1] == pytest.approx(0.8, abs=5e-4)
    assert b.Path(x).saddle_ok()


@pytest.mark.parametrize('learn', [False, True])
def test_pass_of_a_copper_vacancy(learn, tmp_path, monkeypatch):
    """By symmetry the pass lies halfway. There the barrier follows without any search: relax everything around the atom held in the middle.
    With learned forces the same pass must come out of far fewer questions."""
    monkeypatch.chdir(tmp_path)
    cell, x, _, _ = b.hop(bulk('Cu', cubic=True), {'kind': 'vacancy', 'index': 0, 'length': 7})
    asked = []

    class Counted(EMT):
        def calculate(self, *a):
            asked.append(1)
            super().calculate(*a)

    r = search(cell, x['moves'], Counted, learn, FMAX=0.03 if learn else 0.02)
    p = b.Path(r['barrier'])
    assert r['settled'] and r['barrier']['climbed'] == 3
    if learn:
        assert len(asked) < 30  # 80 without
        # DFT itself vouches for the ends and the pass
        assert {0, 3, 6} <= set(r['barrier']['learned']['asked'])

    E = []
    for f in (0, 0.5):
        at = cell.copy()
        for i, v in x['moves'].items():
            at.positions[int(i)] += f * np.array(v)
            if f:
                at.set_constraint(FixAtoms([int(i)]))
        at.calc = EMT()
        BFGS(at, logfile=None).run(fmax=0.002, steps=200)
        E.append(at.get_potential_energy())
    assert p.forward == pytest.approx(E[1] - E[0], abs=0.003)
    assert p.backward == pytest.approx(p.forward, abs=0.002)
    assert p.where == pytest.approx(p.s[-1] / 2, abs=0.03)
    assert p.saddle_ok()
    tries, how = p.tries(300)
    assert how == 'computed' and 1e12 < tries < 3e13  # a few THz, as for every metal


class Springs(Calculator):
    """A pyramid of one atom on three others, held by springs: 1.02 A from the top to each foot, 1.63 A between the feet."""

    implemented_properties = ('energy', 'forces')
    TOP, FEET, K = 1.02, 1.63, 30.0

    def calculate(self, atoms=None, properties=(), system_changes=()):
        super().calculate(atoms, properties, system_changes)
        x, E, F = atoms.positions, 0.0, np.zeros((4, 3))
        for i in range(4):
            for j in range(i):
                v = x[i] - x[j]
                r = np.linalg.norm(v)
                d = r - (self.FEET if j else self.TOP)
                E += self.K / 2 * d**2
                F[i] -= self.K * d * v / r
                F[j] += self.K * d * v / r
        self.results = {'energy': E, 'forces': F}


@pytest.mark.parametrize('angle, shift', [(0.0, 0.0), (0.5, 0.3)])
def test_pyramid_through_its_base(tmp_path, monkeypatch, angle, shift):
    """On the pass the pyramid is flat, and its size there follows from a square equation. An end that comes back turned and shifted is the
    same end: neither the barrier nor the length of the way may change."""
    monkeypatch.chdir(tmp_path)
    s = Springs
    foot = s.FEET / math.sqrt(3)
    turn = 2 * np.pi * np.arange(3) / 3
    x = np.vstack(
        [[0, 0, math.sqrt(s.TOP**2 - foot**2)], np.c_[foot * np.cos(turn), foot * np.sin(turn), 0 * turn]]
    )
    c, d = math.cos(angle), math.sin(angle)
    end = x * [1, 1, -1] @ np.array([[c, 0, d], [0, 1, 0], [-d, 0, c]]) + shift
    r = search(Atoms('NH3', x), dict(enumerate((end - x).tolist())), Springs, MOLECULE=True, SHAKE=False)
    p = b.Path(r['barrier'])

    R = (
        s.TOP + math.sqrt(3) * s.FEET
    ) / 4  # least energy of the flat star: three springs R - TOP, three of length sqrt(3) R - FEET
    flat = 1.5 * s.K * ((R - s.TOP) ** 2 + (math.sqrt(3) * R - s.FEET) ** 2)
    assert r['settled'] and p.forward == pytest.approx(flat, abs=0.002)
    # without the turn: four atoms whose common centre stays, the top moves 2 h against the feet
    assert np.linalg.norm(
        np.subtract(r['barrier']['positions'][-1], r['barrier']['positions'][0])
    ) == pytest.approx(2 * x[0, 2] * math.sqrt(3 / 4), abs=0.01)


class Rippled(Springs):
    """The pyramid with an error of a coarse grid: the energy of every atom has ripples of 0.16 A length, 0.6 meV high."""

    HEIGHT, LENGTH = 0.0006, 0.16
    asked = 0

    def calculate(self, atoms=None, properties=(), system_changes=()):
        super().calculate(atoms, properties, system_changes)
        Rippled.asked += 1
        q = 2 * np.pi / self.LENGTH
        self.results['energy'] += self.HEIGHT * np.cos(q * atoms.positions).sum()
        self.results['forces'] += self.HEIGHT * q * np.sin(q * atoms.positions)


@pytest.mark.parametrize('seed', [5, 8])
def test_a_molecule_on_a_coarse_grid(seed, tmp_path, monkeypatch):
    """Ripples of a grid turn a free molecule. The search followed them for a long time, then took the end for the pass (seed 5) or pushed the only
    picture past the end, from where it climbed until the molecule was torn apart (seed 8)."""
    monkeypatch.chdir(tmp_path)
    s = Rippled
    foot, turn = s.FEET / math.sqrt(3), 2 * np.pi * np.arange(3) / 3
    height = math.sqrt(s.TOP**2 - foot**2)
    x = np.vstack([[0, 0, height], np.c_[foot * np.cos(turn), foot * np.sin(turn), 0 * turn]])
    x += np.random.default_rng(seed).normal(0, 0.03, x.shape) + [3.8, 3.7, 3.2]
    s.asked = 0
    at = Atoms('NH3', x, cell=[7.63, 7.41, 6.39], pbc=True)
    r = search(at, {0: [0, 0, -2 * height]}, s, True, PICTURES=1, FMAX=0.03, MOLECULE=True, SHAKE=False)
    R = (s.TOP + math.sqrt(3) * s.FEET) / 4  # as in the test before
    flat = 1.5 * s.K * ((R - s.TOP) ** 2 + (math.sqrt(3) * R - s.FEET) ** 2)
    assert r['settled'] and max(r['barrier']['E']) == pytest.approx(flat, abs=0.01)
    assert s.asked <= 20


# ---------------------------------------------------------------- the rate
def test_rate_and_diffusion():
    """D = (number of equal hops) length^2 rate / 6 in a cubic crystal, the same in every direction."""
    al = bulk('Al', cubic=True)
    L = b.moves(al, np.zeros(3), al.get_scaled_positions())
    p = b.Path(record([0, 0.3, 0.6, 0.3, 0], vectors=L[0]['vectors']))
    rate = 1e13 * math.exp(-0.6 / (KB * 500))
    assert p.rate(500) == pytest.approx(rate)
    D = 12 * (L[0]['length'] * 1e-8) ** 2 * rate / 6
    assert np.allclose(p.spread(500) / D, np.eye(3), atol=1e-6)
    assert p.rate(p.temperature(1.0)) == pytest.approx(1, rel=1e-6)


def test_diffusion_within_a_layer():
    """A gap in graphene with six equal hops: D = length^2 rate 6 / 4 within the plane. The empty space above is no direction to diffuse in."""
    layer = graphene(vacuum=7.5).repeat((4, 4, 1))
    layer.pbc = True
    far = 2.46 * np.array([[math.cos(a), math.sin(a), 0] for a in np.arange(6) * math.pi / 3])
    x = record(
        [0, 0.6, 0], vectors=far.tolist(), symbols=layer.get_chemical_symbols(), cell=layer.cell[:].tolist()
    )
    x.update(positions=[layer.positions.tolist()] * 3, movers=[0], residual=0.02)
    p = b.Path(x)
    right = 6 * (2.46e-8) ** 2 * p.rate(300) / 4
    assert p.mean_spread(300) == pytest.approx(right)
    items = {i['label']: i for i in b.sections({}, {'barrier': x}, {})[0]['items']}
    D = items['Diffusion coefficient at 300 K']
    assert D['value'] == pytest.approx(right, rel=0.06) and 'Of the gap' in D['note']


def test_frequency_and_zero_point():
    """Vineyard: three frequencies at the start over the two that are left on the pass."""
    v = {'start': [4.0, 5.0, 6.0], 'pass': [-3.0, 5.0, 8.0]}
    p = b.Path(record([0, 0.5, 0], vibrations=v))
    assert p.tries(300) == (pytest.approx(1e12 * 4 * 5 * 6 / (5 * 8)), 'computed')
    assert p.zero_point() == pytest.approx(0.5 * 4.135667696e-3 * (13 - 15))
    for bad in ([-3, -1, 8], [1, 2, 3]):
        q = b.Path(record([0, 0.5, 0], vibrations={**v, 'pass': bad}))
        assert not q.saddle_ok() and q.tries(300)[1] == 'typical' and q.zero_point() is None


def test_uneven_ends_and_a_stop():
    p = b.Path(record([0, 0.4, 0.1], equal=False))
    assert (p.forward, p.backward) == (pytest.approx(0.4), pytest.approx(0.3)) and p.spread(300) is None
    assert p.rate(300, back=True) > p.rate(300) and p.stop() is None
    assert b.Path(record([0, 0.4, 0.2, 0.4, 0])).stop() == pytest.approx(0.2, abs=0.01)


def test_words_for_a_rate():
    assert b._easy(25) == '25 times a second'
    assert b._easy(1 / 7200) == 'once in 2 hours'
    assert b._easy(0) == 'never'


def test_units_of_the_vibrations():
    """An atom of silicon on a spring of 5 eV/A^2: the factor in the script is sqrt(eV / (A^2 u)) / 2 pi in THz."""
    from ase import units

    # units.s: one second in the units of time of ASE
    w = math.sqrt(5 / 28.085) / (2 * math.pi) * units.s * 1e-12
    assert 15.633304 * math.sqrt(5 / 28.085) == pytest.approx(w, rel=1e-5)
    assert '15.633304' in gpaw_barrier.SHAKE


def test_heights_from_a_denser_grid():
    """They replace the energies at the start, the pass and the end, and the pass stays a pass."""
    x = record([0, 0.3, 0.68, 0.4, 0.1], equal=False, slope=[0, 0.7, 0, -0.6, 0])
    p = b.Path({**x, 'dense': {'kpts': [6, 6, 6], 'pass': -0.1, 'end': 0.02}})
    assert p.forward == pytest.approx(0.58) and p.backward == pytest.approx(0.46)
    s, E = p.sampled(2001)
    assert E.max() == pytest.approx(0.58, abs=1e-4) and s[np.argmax(E)] == pytest.approx(p.where, abs=2e-3)
    slope = p.curve(s, 1)
    assert slope[0] == pytest.approx(0, abs=1e-9) and abs(np.diff(slope)).max() < 0.01  # no kinks


def test_only_metals_get_a_denser_grid(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    at = Atoms('Cu', positions=[[-1, 0, 0]], cell=[8, 8, 8], pbc=True)
    used = []

    class Grid(Valley):
        """One filled band. With the dense grid it lies 0.05 eV lower on the pass and 0.01 eV higher at the end."""

        def __init__(self, band=0.0, **_):
            super().__init__()
            self.band = band

        def fixed_density(self, kpts, **_):
            used.append(kpts)
            x = self.atoms.positions[0, 0]
            return Grid(0.01 if x > 0.9 else -0.05 if x > 0 else 0)

        def get_number_of_spins(self):
            return 1

        def get_k_point_weights(self):
            return [1.0]

        def get_occupation_numbers(self, kpt, spin):
            return np.array([2.0, 0])

        def get_eigenvalues(self, kpt, spin):
            return np.array([self.band, 5])

        def get_ibz_k_points(self):
            return np.zeros((1, 3))

    def run(metal, only=True):
        return search(
            at,
            {0: [2, 0, 0]},
            Grid,
            KPTS=(3, 3, 3),
            DENSE=(6, 6, 6),
            METALS_ONLY=only,
            is_metal=lambda calc: metal,
            SETTINGS={'kind': 'own', 'equal': False},
        )['barrier']

    assert 'dense' not in run(False) and not used
    x = run(True)
    assert used == [{'size': (6, 6, 6), 'gamma': True}] * 3
    assert x['dense'] == {'kpts': [6, 6, 6], 'pass': pytest.approx(-0.1), 'end': pytest.approx(0.02)}
    assert b.Path(x).forward == pytest.approx(0.88865, abs=1e-3)
    assert 'dense' in run(False, only=False)


def test_energy_of_filled_bands():
    space = functions(gpaw_barrier.RISE, SMEARING=0.1)
    grid = np.linspace(0, 1, 400, endpoint=False)

    class Chain:
        """A chain of atoms with one orbital each: e = -cos k. Half full: 2 (-1 / pi) eV for each atom."""

        def __init__(self, spins):
            self.spins = spins

        def get_number_of_spins(self):
            return self.spins

        def get_k_point_weights(self):
            return np.full(len(grid), 1 / len(grid))

        def get_eigenvalues(self, kpt, spin):
            return np.array([-np.cos(2 * np.pi * grid[kpt])])

        def get_ibz_k_points(self):
            return grid[:, None]

    for spins in (1, 2):
        assert space['bands_part'](Chain(spins), 1) == pytest.approx(-2 / np.pi, abs=2e-3)


def notes(symbols, movers, **more):
    """What the box "Can I trust it?" says about a finished search: {label: (level, text)}."""
    at = np.zeros((3, len(symbols), 3))
    x = record(
        [0, 0.6796, 0],
        movers=movers,
        symbols=symbols,
        cell=np.eye(3).tolist(),
        positions=at.tolist(),
        residual=0.02,
        **more,
    )
    r, extra, said = {'barrier': x, 'finished': True, 'settled': True}, {}, {}
    job = {'params': {'functional': 'PBE', 'fmax': 0.05, 'options': {}}}
    numbers = {i['label']: i['value'] for part in b.sections(job, r, extra) for i in part['items']}
    b.trust(job, r, extra, lambda level, label, text, *_: said.update({label: (level, text)}))
    return numbers, said


def test_page_does_not_promise_too_much():
    numbers, said = notes(['Al'] * 31, [3])
    assert numbers['Height of the barrier'] == 0.68  # not 0.6796
    assert said['Room for the atoms around it'][0] == 'warn' and 'Hydrogen can tunnel' not in said
    assert notes(['Al'] * 107, [3])[1]['Room for the atoms around it'][0] == 'ok'
    # hydrogen in a metal, and a molecule in which everything is free to move
    assert 'Hydrogen can tunnel' in notes(['Pd'] * 63 + ['H'], [63], kind='interstitial')[1]
    assert 'Hydrogen can tunnel' in notes(['N', 'H', 'H', 'H'], [0], kind='mirror', molecule='pyramid')[1]
