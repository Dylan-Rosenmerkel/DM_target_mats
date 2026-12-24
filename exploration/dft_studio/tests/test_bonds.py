"""The stiffness guessed from bonds: against measured force constants, against the energy of its own springs, what it learns from a step, and what all that
saves on the way to rest."""

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, graphene, molecule
from ase.calculators.calculator import Calculator
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS

from studio.engines.downhill import Downhill
from studio.planewave.bonds import CELL, LEAST, Bonds, Places, best_step, close, corrected, longest, middle

ROCK = {
    name: bulk(name, 'rocksalt', a=a)
    for name, a in (('MgO', 4.21), ('NaCl', 5.64), ('KCl', 6.29), ('LiF', 4.03))
}


def shaken(at, d=0.05, strain=0.0, seed=1):
    at, dice = at.copy(), np.random.default_rng(seed)
    at.positions += dice.normal(scale=d, size=at.positions.shape)
    e = dice.normal(scale=strain, size=(3, 3)) if strain else np.zeros((3, 3))
    at.set_cell(at.cell[:] @ (np.eye(3) + (e + e.T) / 2), scale_atoms=True)
    return at


def turned(at, degrees):
    at = at.copy()
    at.rotate(degrees, (1, 2, 3), center='COP')
    return at


@pytest.mark.parametrize(
    'at, pair, known',  # textbook force constants, eV/A^2; 1 mdyn/A = 6.24 eV/A^2
    [
        (molecule('CH4'), 'CH', 31),
        (molecule('H2O'), 'HO', 48),
        (molecule('C2H6'), 'CC', 28),
        (molecule('C2H4'), 'CC', 60),
        (molecule('N2'), 'NN', 143),
        (molecule('H2CO'), 'CO', 76),
        (bulk('Si'), 'SiSi', 9.5),
        (bulk('Cu'), 'CuCu', 1.8),
        (bulk('Al'), 'AlAl', 1.3),
        (molecule('CO2'), 'CO', 97),
        (molecule('C6H6'), 'CC', 47),
        (molecule('CH3Cl'), 'CCl', 21),
        (ROCK['MgO'], 'MgO', 3.9),  # crystals: from C11, as if only next neighbours held each other
        (ROCK['NaCl'], 'ClNa', 0.86),
        (ROCK['KCl'], 'ClK', 0.79),
    ],
)
def test_stiffness_of_bonds(at, pair, known):
    """Right within a factor of two, over two orders of magnitude."""
    bonds = Bonds(at)
    r = np.linalg.norm(bonds.vectors(), axis=1)
    names = [''.join(sorted((at[a].symbol, at[b].symbol))) for a, b in zip(bonds.i, bonds.j)]
    k = 2 * bonds.k[: len(r)]  # every bond is listed from both of its atoms
    k = k[[n == pair for n in names] & (r < 1.05 * min(x for x, n in zip(r, names) if n == pair))]
    assert known / 2 < k.mean() < 2 * known


@pytest.mark.parametrize(
    'at, known',  # GPa, measured. The rule for the bonds knows none of them
    [
        (bulk('C'), 442),
        (bulk('Si'), 98),
        (bulk('GaAs', 'zincblende', a=5.65), 75),
        (bulk('Al'), 76),
        (bulk('Cu'), 140),
        (bulk('Ni'), 180),
        (bulk('Fe'), 170),
        (ROCK['MgO'], 160),
        (ROCK['NaCl'], 24),
        (ROCK['LiF'], 67),
    ],
)
def test_bulk_modulus(at, known):
    """Stretching the cell evenly, with the atoms in proportion. Outside this range: W comes out at 116 instead of 310 GPa, Na at 13 instead of 6."""
    N = len(at)
    even = (
        np.concatenate([np.zeros(3 * N), np.eye(3).ravel()]) * N
    )  # a strain of one, in the units of the last nine directions
    found = even @ Bonds(at, float(N)).stiffness() @ even / (9 * at.get_volume()) * 160.2177
    assert known / 1.5 < found < 1.5 * known


@pytest.mark.parametrize(
    'at', [bulk('NaCl', 'rocksalt', a=5.5) * (2, 1, 1), graphene(vacuum=5) * (2, 1, 1), molecule('CO2')]
)
def test_stiffness_is_that_of_the_springs(at):
    """Moving atoms and stretching the cell, against differences of the energy of the same springs. The cell of FrechetCellFilter is used as it is."""
    at.pbc = True
    if not at.cell.volume:
        at.center(vacuum=5)
    at = shaken(at, 0.02)
    bonds, N = Bonds(at, float(len(at))), len(at)
    box = FrechetCellFilter(at)
    rest, x0 = bonds.values(bonds.vectors()), box.get_positions()

    def energy(x):
        box.set_positions(x0 + x.reshape(-1, 3))
        springs = 0.5 * bonds.k @ (bonds.values(bonds.vectors()) - rest) ** 2
        return springs + 0.5 * LEAST * (x[: 3 * N] ** 2).sum() + 0.5 * CELL / N * (x[3 * N :] ** 2).sum()

    _, H = bonds.guess(bonds.vectors())
    assert np.allclose(H, H.T) and np.linalg.eigvalsh(H).min() > 0
    for seed in range(3):
        x = 1e-4 * np.random.default_rng(seed).normal(size=3 * N + 9)
        x[3 * N :] = (x[3 * N :].reshape(3, 3) + x[3 * N :].reshape(3, 3).T).ravel() / 2
        assert energy(x) == pytest.approx(0.5 * x @ H @ x, rel=2e-3)


def test_heights_only_where_neighbours_are_flat():
    def heights(name):
        return Bonds(molecule(name)).heights.shape[0]

    assert [heights(n) for n in ('H2O', 'NH3', 'CH4', 'CO2', 'C2H4', 'C6H6')] == [0, 0, 0, 1, 2, 6]
    assert not Bonds(bulk('Cu')).heights.shape[0]
    part = middle(np.array([[1.0, 0, 0], [-2.0, 0, 0]]))
    assert part == pytest.approx([2 / 3, 1 / 3], abs=1e-3)
    sheet = Bonds(graphene(vacuum=5))
    H = sheet.guess(sheet.vectors())[1]
    out = np.array([0, 0, 1, 0, 0, -1.0])
    assert (
        50 < out @ H @ out < 100
    )  # both atoms leave the plane, against each other: 2 x 12 u (2 pi 26.7 THz)^2 = 70 eV/A^2


@pytest.mark.parametrize('name', ['C6H6', 'CH3CH2OH', 'CO2'])
def test_turning_costs_nothing(name):
    at = molecule(name)
    bonds = Bonds(at)
    rest = bonds.values(bonds.vectors())
    at.positions = turned(at, 50).positions
    assert np.allclose(bonds.values(bonds.vectors()), rest, atol=1e-6)


def test_a_curved_step_keeps_the_bonds():
    at = molecule('C6H6')
    bonds, lengths = Bonds(at), np.linalg.norm(at.positions[1:] - at.positions[:-1], axis=1)
    start = bonds.vectors()
    at.positions += np.cross(
        [0, 0, 0.3], at.positions - at.positions.mean(axis=0)
    )  # the straight step of a turn: 4 % too long
    assert abs(np.linalg.norm(np.diff(at.positions, axis=0), axis=1) - lengths).max() > 0.04
    bonds.straighten(start)
    assert np.allclose(np.linalg.norm(np.diff(at.positions, axis=0), axis=1), lengths, atol=5e-4)


def test_what_a_step_teaches():
    """After one step the stiffness foresees that step exactly, and nothing is left to learn from springs that behave as guessed."""
    at = shaken(bulk('Al', cubic=True), 0.1)
    bonds, start, x = Bonds(at), None, at.positions.copy()
    bonds.stiffness()
    start, move = bonds.vectors(), 0.01 * np.random.default_rng(2).normal(size=12)
    springs = bonds.guess(start)[1]
    after = np.zeros(12) + springs @ move
    at.positions += move.reshape(-1, 3)
    assert abs(bonds.learn(start, move, np.zeros(12), after)).max() < 0.02 * abs(after).max()
    bonds.steps = []
    at.positions = x
    bonds.stiffness()
    at.positions = x + move.reshape(-1, 3)
    missed = bonds.learn(start, move, np.zeros(12), 1.7 * after)
    assert abs(missed - 0.7 * after).max() < 0.02 * abs(after).max()
    assert np.allclose(bonds.stiffness() @ move, 1.7 * after, rtol=0.03, atol=0.03 * abs(after).max())


class Hinge(Calculator):
    """A stiff bond in a weak field that turns it."""

    implemented_properties = ['energy', 'forces']

    def calculate(self, atoms=None, properties=('energy',), system_changes=('positions',)):
        super().calculate(atoms, properties, system_changes)
        d, field = atoms.positions[1] - atoms.positions[0], np.array([0.3, 0, 0])
        r = np.linalg.norm(d)
        f = 140 * (r - 1.1) * d / r - field
        self.results = {'energy': 70 * (r - 1.1) ** 2 - field @ d, 'forces': np.array([f, -f])}


@pytest.mark.parametrize('degrees, most', [(30, 5), (90, 8), (150, 12)])
def test_a_stiff_bond_that_has_to_turn(degrees, most):
    """BFGS needs 43, 102 and 167 steps."""
    a = np.radians(degrees)
    at = Atoms('N2', positions=[[0, 0, 0], [1.1 * np.cos(a), 1.1 * np.sin(a), 0]])
    at.calc = Hinge()
    mover = Downhill(at, logfile=None)
    assert mover.run(fmax=0.01, steps=most)
    assert at.get_potential_energy() == pytest.approx(-0.3303, abs=2e-4)


class Off(Calculator):
    """Every atom of the first kind wants to leave the middle of its cage, to one side or the other: a crystal on a hump."""

    implemented_properties = ['energy', 'forces']

    def calculate(self, atoms=None, properties=('energy',), system_changes=('positions',)):
        super().calculate(atoms, properties, system_changes)
        x = atoms.positions - self.parameters['home']
        slope = 8 * x
        slope[0, 2] = -1.5 * x[0, 2] + 20 * x[0, 2] ** 3
        well = -0.75 * x[0, 2] ** 2 + 5 * x[0, 2] ** 4 + 4 * (x**2).sum() - 4 * x[0, 2] ** 2
        self.results = {'energy': well, 'forces': -slope}


@pytest.mark.parametrize('off', [0.002, 0.02, 0.1])
def test_leaves_a_hump(off):
    """The start is almost on top, where the energy curves down. The end is one of the two wells beside it."""
    at = bulk('NaCl', 'rocksalt', a=5.6)
    home = at.positions.copy()
    at.positions += np.array([[0.05, -0.05, off], [0.05, 0, 0.05]])
    at.calc = Off(home=home)
    assert Downhill(at, logfile=None).run(fmax=0.005, steps=15)
    assert abs((at.positions - home)[0, 2]) == pytest.approx(np.sqrt(1.5 / 20), abs=2e-3)


def test_best_step():
    """Never longer than allowed, straight to the bottom when that is close enough, else lower in energy than any other step of that length."""
    dice = np.random.default_rng(4)
    for curve in ([1, 3, 9, 30, 80, 200], [-2, 3, 9, 30, 80, 200]):
        turn = np.linalg.qr(dice.normal(size=(6, 6)))[0]
        H, uphill = turn @ np.diag(np.array(curve, float)) @ turn.T, dice.normal(size=6)

        def energy(x, H=H, uphill=uphill):
            return uphill @ x + x @ H @ x / 2

        for radius in (0.01, 0.1, 5):
            step = best_step(H, uphill, radius)
            assert longest(step) < 1.001 * radius
            straight = -np.linalg.solve(H, uphill)
            if curve[0] > 0 and longest(straight) < radius:
                assert np.allclose(step, straight)
            else:
                assert longest(step) > 0.99 * radius
                others = dice.normal(size=(300, 6)) - 2 * uphill
                others *= np.linalg.norm(step) / np.linalg.norm(others, axis=1)[:, None]
                assert energy(step) < min(energy(x) for x in others)
    scale = np.array([1, 1, 1, 10, 10, 10.0])
    step = best_step(H, uphill, 0.1, scale)
    assert 0.099 < longest(step * scale) < 0.1001


def test_correction_can_find_a_direction_that_curves_down():
    H, move = 5 * np.eye(3), np.array([0.1, 0, 0])
    for real in (3.0, -2.0):
        new = corrected(H, move, real * move)
        assert np.allclose(new @ move, real * move) and np.allclose(new[1:, 1:], H[1:, 1:])


@pytest.mark.parametrize('moving_cell, most', [(False, 0.5), (True, 0.35)])
def test_rest_in_fewer_steps(moving_cell, most):
    at = bulk('Cu', cubic=True) * (2, 2, 2)
    at.numbers[np.random.default_rng(0).permutation(32)[:10]] = 79
    at = shaken(at, 0.03, 0.02 if moving_cell else 0)
    steps, energies = [], []
    for method in (BFGS, Downhill):
        x = at.copy()
        x.calc = EMT()
        mover = method(FrechetCellFilter(x) if moving_cell else x, logfile=None)
        assert mover.run(fmax=0.01, steps=200)
        steps.append(mover.nsteps)
        energies.append(x.get_potential_energy())
    assert steps[1] < most * steps[0]
    assert energies[1] == pytest.approx(energies[0], abs=2e-3)


def test_what_is_held_does_not_move():
    at = shaken(bulk('Al', cubic=True), 0.1)
    at.set_constraint(FixAtoms([0, 2]))
    H = Bonds(at).stiffness()
    assert np.allclose(H[:3, :3], LEAST * np.eye(3)) and not H[:3, 3:].any() and not H[3:6, 6:9].any()
    start = at.positions.copy()
    at.calc = EMT()
    assert Downhill(at, logfile=None).run(fmax=0.02, steps=50)
    assert np.allclose(at.positions[[0, 2]], start[[0, 2]])


def test_lonely_atoms_have_a_stiffness_too():
    at = Atoms('Ar', cell=[9, 9, 9], pbc=True)
    bonds = Bonds(at)
    assert np.allclose(bonds.stiffness(), LEAST * np.eye(3))
    bonds.straighten(bonds.vectors())


@pytest.mark.parametrize('name', ['skewed', 'layer', 'molecule', 'one atom', 'outside'])
def test_neighbours_are_those_of_ase(name):
    at = {
        'skewed': shaken(bulk('Bi', 'rhombohedral', a=4.75, alpha=57.2), 0.1),
        'layer': graphene(vacuum=None) * (2, 1, 1),
        'molecule': molecule('CH3CH2OH'),
        'one atom': bulk('Cu'),
        'outside': shaken(bulk('NaCl', 'rocksalt', a=5.6) * (2, 1, 1), 0.1),
    }[name]
    if name == 'outside':  # atoms that left the cell
        at.positions += np.array([[0, 0, 0], [1, -2, 0], [0, 3, 0], [-1, 0, 1]]) @ at.cell[:]
    from ase.neighborlist import neighbor_list

    def table(i, j, copy, r):
        order = np.lexsort([*copy.T, j, i])
        return i[order], j[order], copy[order], r[order]

    ours = table(*close(at.positions, at.cell[:], at.pbc, 4.4))
    for a, b in zip(ours, table(*neighbor_list('ijSd', at, 4.4))):
        assert np.allclose(a, b)


def test_without_ase():
    """The built-in engine passes plain arrays."""
    at = shaken(bulk('NaCl', 'rocksalt', a=5.6) * (2, 1, 1), 0.1)
    plain = Places(at.symbols, at.positions, at.cell[:])
    assert np.allclose(Bonds(plain).stiffness(), Bonds(at).stiffness())


def test_atoms_that_are_held_never_move():
    """An oxygen atom beside its place on copper, whose lower half stands for the crystal below: the same end as with BFGS, in far fewer steps."""
    from ase.build import add_adsorbate, fcc111
    from ase.constraints import FixAtoms
    from ase.optimize import BFGS

    def go(method):
        at = fcc111('Cu', (2, 2, 4), vacuum=7)
        add_adsorbate(at, 'O', 1.3, 'bridge')
        at.positions[-1] += [0.15, 0.1, 0]
        at.pbc = True
        held = np.flatnonzero(at.positions[:, 2] < 10)
        at.set_constraint(FixAtoms(held))
        first = at.positions.copy()
        at.calc = EMT()
        way = method(at, logfile=None)
        assert way.run(fmax=0.01, steps=200)
        assert len(held) == 8 and np.array_equal(at.positions[held], first[held])
        assert np.abs(at.positions - first).max() > 0.1
        return at.get_potential_energy(), way.nsteps

    (e, n), (e_bfgs, n_bfgs) = go(Downhill), go(BFGS)
    assert e == pytest.approx(e_bfgs, abs=1e-3) and n < n_bfgs / 2
