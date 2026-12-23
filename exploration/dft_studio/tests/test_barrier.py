"""Hops of atoms: the moves a crystal offers, the search for the pass with fast models of the forces, and the rate against textbook formulas."""

import math

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, minimize_rotation_and_translation, molecule
from ase.calculators.calculator import Calculator
from ase.calculators.emt import EMT
from ase.calculators.singlepoint import SinglePointCalculator
from ase.constraints import FixAtoms
from ase.mep import NEB
from ase.mep.neb import NEBOptimizer
from ase.optimize import BFGS

from studio import barrier as b
from studio import structures as S
from studio.engines import gpaw_barrier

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
def search(at, moves, model, **settings):
    """Runs the script of the job with a fast model of the forces in place of GPAW."""
    out = {}

    def attach(x, **_):
        x.calc = model()

    def downhill(x, fmax, steps, log, at=None):
        return BFGS(x, logfile=None).run(fmax=fmax, steps=steps)

    space = {
        'np': np,
        'atoms': at.copy(),
        'attach': attach,
        'downhill': downhill,
        'progress': lambda *a: None,
        'save': lambda **k: out.update(k),
        'RESULTS': out,
        'SinglePointCalculator': SinglePointCalculator,
        'minimize_rotation_and_translation': minimize_rotation_and_translation,
        'NEB': NEB,
        'NEBOptimizer': NEBOptimizer,
        'MOVES': {int(i): v for i, v in moves.items()},
        'CHARGE': 0,
        'PICTURES': 5,
        'ASIDE': True,
        'FMAX': 0.02,
        'SPIN': False,
        'MOLECULE': False,
        'SHAKE': True,
        'SETTINGS': {'kind': 'vacancy', 'equal': True},
        **settings,
    }
    exec(gpaw_barrier.BODY + (gpaw_barrier.SHAKE if space['SHAKE'] else ''), space)
    return out


def test_pass_of_a_copper_vacancy(tmp_path, monkeypatch):
    """By symmetry the pass lies halfway. There the barrier follows without any search: relax everything around the atom held in the middle."""
    monkeypatch.chdir(tmp_path)
    cell, x, _, _ = b.hop(bulk('Cu', cubic=True), {'kind': 'vacancy', 'index': 0, 'length': 7})
    r = search(cell, x['moves'], EMT)
    p = b.Path(r['barrier'])
    assert r['settled'] and r['barrier']['climbed'] == 3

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

    w = (
        math.sqrt(5 / 28.085) / (2 * math.pi) * units.s * 1e-12
    )  # units.s: one second in the units of time of ASE
    assert 15.633304 * math.sqrt(5 / 28.085) == pytest.approx(w, rel=1e-5)
    assert '15.633304' in gpaw_barrier.SHAKE
