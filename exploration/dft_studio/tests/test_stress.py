"""The stress of our own engine: against energies, against Quantum ESPRESSO 7.6, and in what is built on it. Silicon at a low cutoff."""

import importlib.util
import json
import os

import numpy as np
import pytest
from ase.build import bulk
from ase.calculators.lj import LennardJones
from ase.filters import FrechetCellFilter

from studio.planewave import library, scf
from studio.planewave.bonds import Flexible
from studio.planewave.calculation import GPA, Calculation
from studio.planewave.crystal import HARTREE, Crystal
from studio.planewave.dispersion import attraction
from studio.planewave.pseudo import Pseudo
from studio.planewave.scf import ground_state
from studio.planewave.stress import allowed, missing, strained, stress

HERE = os.path.dirname(os.path.abspath(__file__))
FILE = os.path.join(HERE, '..', '..', '..', 'dft', 'Si_epw', 'pseudo', 'Si_ONCV_PBE-1.0.upf')
CUBIC = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)
SKEW = 5.1 * np.array([[0, 1, 1.05], [1.02, 0, 1], [0.97, 1.03, 0.04]])  # bohr, no symmetry left
UNIT = 29421.02648  # GPa in 1 Hartree/bohr^3
libxc = pytest.mark.skipif(library.path('xc') is None, reason='needs libxc')
d3 = pytest.mark.skipif(importlib.util.find_spec('dftd3') is None, reason='needs dftd3')


@pytest.fixture(scope='module')
def silicon():
    return Pseudo(FILE)


@pytest.fixture
def held(monkeypatch):
    """Every momentum keeps the plane waves that it had in the first crystal."""
    waves, new = {}, scf.Momentum

    class Held(new):
        def __init__(self, crystal, k, m=None, **more):
            key = tuple(np.round(k, 6))
            super().__init__(crystal, k, waves.get(key, m), **more)
            waves.setdefault(key, self.m)

    monkeypatch.setattr(scf, 'Momentum', Held)


@pytest.mark.parametrize(
    'functional, more',
    [
        ('PBE', {}),
        ('PBE', {'width': 0.01, 'smearing': 'cold'}),
        pytest.param('PBE', {'d3': 'd3bj'}, marks=d3),
        pytest.param('MGGA_X_R2SCAN+MGGA_C_R2SCAN', {}, marks=libxc),
    ],
    ids=['PBE', 'metal', 'D3', 'r2SCAN'],
)
def test_all_components_are_slopes_of_the_energy(silicon, held, functional, more):
    """In a crystal without symmetry, with the same plane waves in every cell."""
    more = dict(more)
    kind = more.pop('d3', None)
    c = Crystal(SKEW, [[0.01, 0, 0], [0.26, 0.23, 0.27]], [silicon] * 2, 7.0)
    assert len(allowed(c)) == 6

    def pull(x):
        return attraction(kind, 'PBE', x, ['Si', 'Si']) if kind else (0.0, 0.0)

    def run(x):
        return ground_state(x, (2, 1, 1), functional=functional, tol=1e-12, pull=pull(x), **more)

    S = stress(c, run(c), [lambda x: pull(x)[0]] if kind else [])
    step = 1e-3
    for e in np.linalg.qr(np.random.default_rng(1).normal(size=(6, 6)))[0][
        :3
    ]:  # three strains out of all six components
        e = np.array([[e[0], e[5], e[4]], [e[5], e[1], e[3]], [e[4], e[3], e[2]]])
        slope = run(strained(c, step * e))['energy'] - run(strained(c, -step * e))['energy']
        assert (S * e).sum() * UNIT == pytest.approx(slope / (2 * step) / c.volume * UNIT, abs=0.002)


def test_symmetry_leaves_few_strains(silicon):
    diamond = Crystal(5.13 * CUBIC, [[0, 0, 0], [0.25, 0.25, 0.25]], [silicon] * 2, 6.0)
    ways = allowed(diamond)
    assert len(ways) == 1 and np.allclose(np.abs(ways[0]), np.eye(3) / np.sqrt(3))
    long = Crystal(5.13 * CUBIC @ np.diag([1, 1, 1.02]), [[0, 0, 0], [0.25, 0.25, 0.25]], [silicon] * 2, 6.0)
    ways = allowed(long)
    assert (
        len(ways) == 2 and np.allclose(ways, ways * np.eye(3)) and np.allclose(ways[:, 0, 0], ways[:, 1, 1])
    )


def test_against_quantum_espresso(silicon):
    """The same file, cutoff and momenta."""
    with open(os.path.join(HERE, 'stress_reference.json'), encoding='utf-8') as f:
        q = json.load(f)
    c = Crystal(q['cell'], q['at'], [silicon] * 2, q['cutoff'])
    r = ground_state(c, (q['k'],) * 3, tol=1e-12)
    assert np.abs(stress(c, r) * UNIT - q['stress']).max() < 0.005
    assert r['energy'] == pytest.approx(q['energy'], abs=1e-3 / HARTREE)


def test_waves_that_enter_a_larger_cell(silicon):
    """With the part of the missing waves, the stress at a very low cutoff comes near that of a high one."""
    found = []
    for cutoff in (5.0, 18.0):
        c = Crystal(5.13 * CUBIC, [[0, 0, 0], [0.25, 0.25, 0.25]], [silicon] * 2, cutoff)
        r = ground_state(c, (2, 2, 2), tol=1e-10)
        found.append([x[0, 0] * UNIT for x in (stress(c, r), missing(c, r))])
    (low, lack), (high, rest) = found
    assert abs(low - high) > 3 and abs(rest) < 0.2
    assert low + lack == pytest.approx(high + rest, abs=0.25 * abs(low - high))


# ---------------------------------------------------------------- what is built on it
@pytest.fixture
def run(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    def run(cell, atoms, **more):
        given = {'functional': 'PBE', 'cutoff': 200, 'kpts': (3, 3, 3), 'smearing': 0.05, 'accuracy': 1e-9}
        return Calculation(cell, [('Si', *a) for a in atoms], {'Si': FILE}, **{**given, **more})

    return run


def saved():
    with open('planewave.json', encoding='utf-8') as f:
        return json.load(f)


def test_coordinates_of_atoms_and_cell_in_one():
    """The same as those of ASE, whose rows for the cell carry a constant on top."""
    rng = np.random.default_rng(2)
    at = bulk('Ar', 'hcp', a=3.6, c=6.1)
    at.positions += 0.1 * rng.random((2, 3))
    at.calc = LennardJones(epsilon=0.5, sigma=3.2, rc=9.0)
    theirs, ours = FrechetCellFilter(at), Flexible(list(at.symbols), at.positions, at.cell[:])
    x, move = theirs.get_positions(), 0.3 * rng.random((5, 3))
    move[-3:] += move[-3:].T.copy()
    constant = x - ours.coordinates()
    theirs.set_positions(x + move)
    ours.put(x + move - constant)
    assert np.allclose(ours.cell, at.cell[:], atol=1e-12) and np.allclose(
        ours.positions, at.positions, atol=1e-12
    )
    push = ours.forces(at.get_forces(), at.get_stress(voigt=False))
    assert np.allclose(push, theirs.get_forces(), atol=1e-12) and np.abs(push).max() > 0.1


def test_a_strained_cell_goes_back(run):
    """Silicon in a cell that is too long, too narrow and sheared: relaxed it is cubic again, at the volume of lowest energy."""
    strain = np.array([[-0.01, 0.006, 0], [0.006, 0.015, 0], [0, 0, 0.01]])
    c = run(5.43 / 2 * CUBIC @ (np.eye(3) + strain), [(0, 0, 0), (0.26, 0.25, 0.245)])
    c.relax(0.005, cell=True)
    q = saved()
    cell = np.array(q['frames'][-1]['cell'])
    metric = cell @ cell.T
    side = np.sqrt(np.trace(metric) / 3)
    assert q['relaxed'] and np.allclose(metric / side**2, 0.5 + 0.5 * np.eye(3), atol=2e-3)
    assert np.abs(np.array(q['stress_GPa'])).max() < 0.05
    cube = run(5.43 / 2 * CUBIC, [(0, 0, 0), (0.25, 0.25, 0.25)], cutoff=500)
    cube.equation_of_state([0.98, 0.99, 1.0, 1.01, 1.02])
    q = saved()
    fit = np.polyfit(np.cbrt(4 * np.array(q['volumes'])), q['energies'], 3)
    slope = np.polyder(fit)
    lowest = min(np.roots(slope).real, key=lambda a: abs(a - 5.45))
    assert side * np.sqrt(2) == pytest.approx(lowest, abs=0.012)


def test_a_direction_that_stays(run):
    """Empty space above a layer keeps its height."""
    height = 9.0
    a = 3.75
    c = run(
        np.array([[a, 0, 0], [-a / 2, a * np.sqrt(3) / 2, 0], [0, 0, height]]),
        [(1 / 3, 2 / 3, 0.47), (2 / 3, 1 / 3, 0.53)],
        kpts=(3, 3, 1),
        accuracy=1e-7,
    )
    c.relax(0.05, cell=True, empty=(2,))
    q = saved()
    assert q['relaxed'] and np.allclose(q['frames'][-1]['cell'][2], [0, 0, height], atol=1e-9)
    assert abs(np.linalg.norm(q['frames'][-1]['cell'][0]) - a) > 0.02


def test_stiffness(run):
    """The slope of the stress of a shear is the curvature of the energy, with the atoms at rest in both. In a crystal under pressure the energy bends
    more: a shear matrix 1 + e also makes the cell smaller, by its square."""
    size, more = (
        0.02,
        {'cutoff': 800, 'kpts': (2, 2, 2)},
    )  # high: the energy of a small strain drowns in waves that enter one by one
    c = run(5.43 / 2 * CUBIC, [(0, 0, 0), (0.25, 0.25, 0.25)], **more)
    c.elastic([3], size, 0.001)
    q = saved()
    assert q['relaxed'] and set(q['elastic']) == {'3+', '3-'}
    stiff = (q['elastic']['3+'][3] - q['elastic']['3-'][3]) / (2 * size)
    energies = []
    for x in (-size, 0, size):
        shear = np.eye(3)
        shear[1, 2] = shear[2, 1] = x / 2
        d = run(5.43 / 2 * CUBIC @ shear, [(0, 0, 0), (0.25, 0.25, 0.25)], **more)
        d.relax(0.001)
        energies.append(saved()['energy_eV'])
    volume = 5.43**3 / 4
    curve = (energies[0] + energies[2] - 2 * energies[1]) / size**2 / volume * GPA
    pressure = -np.mean([np.mean(q['elastic'][x][:3]) for x in ('3+', '3-')])
    assert 60 < stiff < 110 and pressure > 1
    assert stiff + pressure / 2 == pytest.approx(curve, rel=0.01)


def test_forces_of_moved_atoms(run):
    """The forces are the slope of the energy, and together they vanish."""
    c = run(5.43 / 2 * CUBIC, [(0, 0, 0), (0.25, 0.25, 0.25)])
    c.displacements([(0, (0.02, 0, 0)), (1, (0, 0, 0.02))])
    F = np.array(saved()['phonon_forces'])
    assert F.shape == (2, 2, 3) and np.abs(F.sum(axis=1)).max() < 1e-3
    assert F[0, 0, 0] < -0.1 and F[0, 0, 0] == pytest.approx(F[1, 1, 2], rel=1e-3)
