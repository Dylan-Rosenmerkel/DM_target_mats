"""Ground states with a magnetic moment (planewave), on systems that need the silicon file only: a molecule of two atoms, whose two outermost electrons
have parallel spins, and the crystal, which has no moment."""

import numpy as np
import pytest
from ase import Atoms
from pseudo_files import SOURCE

from studio import methods as M
from studio.planewave import library
from studio.planewave.atoms import Engine
from studio.planewave.calculation import Calculation, moments
from studio.planewave.crystal import BOHR, HARTREE, Crystal
from studio.planewave.forces import forces
from studio.planewave.pseudo import Pseudo
from studio.planewave.scf import fill, whole_bands
from studio.planewave.stress import strained, stress

pytestmark = pytest.mark.skipif(not library.path('xc'), reason='needs libxc')
BOX = np.diag([5.5, 5.0, 6.5])
FCC = 5.43 / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)


@pytest.fixture(autouse=True)
def own_folder(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


def molecule(length=2.3, cell=BOX, **more):
    given = {'functional': 'PBE', 'cutoff': 130, 'kpts': (1, 1, 1), 'smearing': 0.05, 'accuracy': 1e-8}
    atoms = [('Si', 0.1, 0.1, 0.1), ('Si', 0.1, 0.1, 0.1 + length / cell[2][2])]
    return Calculation(cell, atoms, {'Si': SOURCE}, **{**given, 'moments': (1, 1), **more})


def test_which_bands_are_full():
    """Of all ways to divide the electrons between both directions the one with the widest gap, unless their difference is given."""
    up, down = np.array([[0.0, 1, 2, 9], [0.1, 1.2, 2.5, 9]]), np.array([[0.5, 5, 6, 9], [0.4, 5.5, 6, 9]])
    both = np.concatenate([up, down])
    assert whole_bands(both, 4, 2) == ((3, 1), 2.5, 5.0)
    assert whole_bands(both, 4, 2, 0) == ((2, 2), 5.5, 2.0)
    assert whole_bands(up, 2) == ((2,), 1.2, 2.0)
    counts, top, bottom = whole_bands(both, 0, 2)
    assert counts == (0, 0) and top == -np.inf and bottom == 0


def test_filling():
    """Across a gap the bands of each direction are full or empty. With a given number of unpaired electrons each direction has a level of its own."""
    w = np.array([0.5, 0.5, 0.5, 0.5])
    e = np.concatenate([[[0.0, 1, 2, 9], [0.1, 1.2, 2.5, 9]], [[0.5, 5, 6, 9], [0.4, 5.5, 6, 9]]])
    f, level, extra = fill(e, w, 4, 0.01, 'cold', holds=1, spins=2)
    assert f.sum(axis=1).tolist() == [3, 3, 1, 1] and 2.5 < level < 5 and extra == 0
    f, level, _ = fill(e, w, 4, 0.01, 'cold', holds=1, spins=2, unpaired=0)
    assert f.sum(axis=1).tolist() == [2, 2, 2, 2] and level == pytest.approx((5.5 + 6) / 2)
    f, level, _ = fill(e, w, 4, 0.2, 'gauss', holds=1, spins=2, unpaired=1)
    assert w[:2] @ f[:2].sum(axis=1) == pytest.approx(2.5) and w[2:] @ f[2:].sum(axis=1) == pytest.approx(1.5)


def test_without_a_moment_nothing_changes():
    """Silicon with two densities that happen to be equal."""
    given = {'functional': 'PBE', 'cutoff': 130, 'kpts': (2, 2, 2), 'smearing': 0.02, 'accuracy': 1e-9}
    atoms = [('Si', 0, 0, 0), ('Si', 0.26, 0.24, 0.25)]
    plain, twice = (
        Calculation(FCC, atoms, {'Si': SOURCE}, **given, **more) for more in ({}, {'moments': (0, 0)})
    )
    (_, a), (c, b) = plain.ground_state(), twice.ground_state()
    n = a['bands'].shape[1]
    assert b['energy'] == pytest.approx(a['energy'], abs=1e-7) and twice.full == [4, 4] and not twice.metal
    assert np.abs(np.array(plain.results['forces']) - twice.results['forces']).max() < 1e-4
    assert np.abs(b['bands'].reshape(2, -1, b['bands'].shape[1])[:, :, :n] - a['bands']).max() < 1e-5
    assert np.abs(twice.stress(c, b)[0] - plain.stress(plain.crystal(), a)[0]).max() < 1e-5


def test_parallel_spins():
    """Two silicon atoms: both ways to say so give two unpaired electrons, which lower the energy by several tenths of an eV."""
    free, fixed, none = molecule(), molecule(unpaired=2), molecule(moments=None)
    E = [run.ground_state()[1]['energy'] * HARTREE for run in (free, fixed, none)]
    assert E[0] == pytest.approx(E[1], abs=1e-5) and E[0] < E[2] - 0.2
    for run in (free, fixed):
        assert run.full == [5, 3] and run.results['total_moment'] == pytest.approx(2, abs=1e-6)
        assert run.results['moments'] == pytest.approx([1, 1], abs=1e-3)
    paired = molecule(unpaired=0)
    assert paired.ground_state()[1]['energy'] * HARTREE > E[0] + 0.1
    assert paired.full == [4, 4] and abs(paired.results['total_moment']) < 1e-6


class Trapped(Calculation):
    """Without a moment, and with no way out but a fresh start: every cycle that knows the one before keeps as many electrons of each spin."""

    def solve(self, crystal, kpts=None, accuracy=None):
        fresh = self.cycles and not self.past.last
        self.unpaired = crystal.unpaired = None if fresh or self.unpaired is None else 0
        return super().solve(crystal, kpts, accuracy)


def test_moments_come_back():
    given = {'functional': 'PBE', 'cutoff': 130, 'kpts': (1, 1, 1), 'smearing': 0.05, 'accuracy': 1e-8}
    atoms = [('Si', 0.1, 0.1, 0.1), ('Si', 0.1, 0.1, 0.1 + 2.3 / BOX[2][2])]
    run = Trapped(BOX, atoms, {'Si': SOURCE}, moments=(1, 1), unpaired=0, **given)
    c = run.crystal()
    r = run.solve(c)
    assert abs(moments(c, r)['total_moment']) < 1e-3
    better = run.revived(c, r)
    assert moments(c, better)['total_moment'] == pytest.approx(2, abs=1e-3)
    assert better['energy'] < r['energy'] - 0.1 / HARTREE
    assert run.revived(c, better) is better
    # A relaxation goes on from there, because with moments the atoms rest elsewhere
    run, free = Trapped(BOX, atoms, {'Si': SOURCE}, moments=(1, 1), unpaired=0, **given), molecule()
    run.relax(0.05, steps=20)
    free.relax(0.05, steps=20)
    e = np.array([x['e'] for x in run.results['frames']])
    assert run.results['relaxed'] and run.results['total_moment'] == pytest.approx(2, abs=1e-3)
    assert np.diff(e).min() < -0.1
    assert e[-1] == pytest.approx(free.results['energy_eV'], abs=2e-3)


def test_crystals_without_moments_stay_so():
    """The second start finds nothing better, and the run goes on with what it knew."""
    atoms = [('Si', 0, 0, 0), ('Si', 0.26, 0.24, 0.25)]
    given = {'functional': 'PBE', 'cutoff': 130, 'kpts': (2, 2, 2), 'smearing': 0.02, 'accuracy': 1e-8}
    run = Calculation(FCC, atoms, {'Si': SOURCE}, moments=(1, 1), **given)
    c = run.crystal()
    r = run.solve(c)
    known, full = run.past, run.full
    assert run.revived(c, r) is r and run.past is known and run.full is full


@pytest.mark.parametrize('functional', ['PBE', 'PBE0', 'MGGA_X_TPSS+MGGA_C_TPSS', 'EXX'])
def test_forces_are_slopes_of_the_energy(functional):
    step, run = 0.01, molecule(functional=functional)
    c, r = run.ground_state(with_forces=False)
    F = forces(c, r) * HARTREE / BOHR
    E = [molecule(2.3 + s * step, functional=functional).ground_state(False)[1]['energy'] for s in (-1, 1)]
    slope = (E[1] - E[0]) * HARTREE / (2 * step)
    assert np.abs(F[:, :2]).max() < 1e-3 and F[1, 2] == pytest.approx(-slope, abs=2e-3)
    assert F[0, 2] == pytest.approx(slope, abs=2e-3)


@pytest.mark.parametrize('functional', ['PBE', 'MGGA_X_TPSS+MGGA_C_TPSS'])
def test_stress_is_the_slope_for_a_strain(functional):
    """All plane waves follow the strain, a mixture of a stretch along the molecule and one across it."""
    run, e = molecule(functional=functional), 0.002 * np.diag([0.3, 0.3, 1.0])
    c, r = run.ground_state(with_forces=False)
    slope = (run.solve(strained(c, e))['energy'] - run.solve(strained(c, -e))['energy']) / 2 / c.volume
    assert (stress(c, r) * e).sum() == pytest.approx(slope, rel=1e-3)


def test_helpers_find_the_same():
    """The momenta of both directions divided among several processes."""
    made = [molecule(kpts=(1, 2, 2), cores=n).ground_state()[1] for n in (1, 3)]
    assert made[0]['energy'] == pytest.approx(made[1]['energy'], abs=1e-8)
    assert np.abs(made[0]['bands'][:, :5] - made[1]['bands'][:, :5]).max() < 1e-5


def test_opposite_moments_have_equal_bands():
    """An inversion or a shift that turns every moment round makes the bands of both directions the same."""
    si, cube = Pseudo(SOURCE), np.eye(3) * 7.0
    crystal = lambda places, moments: Crystal(cube, places, [si] * len(places), 2.0, moments=moments)  # noqa: E731
    pair = [[0, 0, 0], [0.5, 0.5, 0.5]]
    assert crystal(pair, (1, -1)).balanced and not crystal(pair, (1, 1)).balanced
    assert not crystal(pair, (1, -0.5)).balanced and not crystal(pair, None).balanced
    assert crystal([[0, 0, 0], [0.31, 0.2, 0.11]], (1, -1)).balanced  # the inversion between the two
    assert not crystal([[0, 0, 0], [0.31, 0.2, 0.11], [0.5, 0.5, 0.5]], (1, -1, 0)).balanced


def test_bands_of_both_directions():
    run = molecule(cell=np.diag([7.5, 7.0, 9.0]))  # so far from its neighbours that the bands do not overlap
    run.bands(np.array([[0, 0, 0], [0.5, 0, 0]]), empty=3, spacing=0.8)
    q = run.results
    assert np.shape(q['path'])[:2] == (2, 2) and np.shape(q['eigenvalues'])[:2] == (2, 1)
    edges, each = q['edges'], q['edges']['each']
    assert edges['vbm'] == max(x['vbm'] for x in each) == each[edges['spins']['vbm']]['vbm']
    assert edges['cbm'] == min(x['cbm'] for x in each) == each[edges['spins']['cbm']]['cbm']
    assert 0.1 < edges['cbm'] - edges['vbm'] < edges['direct_gap'] == min(x['direct_gap'] for x in each)
    e, up, down = np.array(q['dos']['e']), *np.array(q['dos']['spins'])
    held = [curve[e < (edges['vbm'] + edges['cbm']) / 2].sum() * (e[1] - e[0]) for curve in (up, down)]
    assert held == pytest.approx([5, 3], abs=0.02)


def test_what_the_atoms_start_with():
    """Large moments beside atoms that take electrons, the smaller ones of the metal in metals and alloys."""
    start = lambda *symbols: M.starting_moments(symbols, {'spin': True})  # noqa: E731
    assert start('Ni') == {'Ni': 0.8} and start('Ni', 'O') == {'Ni': 2} and start('Fe', 'Al') == {'Fe': 2.5}
    assert start('Ni', 'Fe', 'Fe', 'O', 'O', 'O', 'O') == {'Fe': 4, 'Ni': 2}
    assert start('Cu', 'Fe', 'S', 'S') == {'Fe': 4} and start('Cu', 'O') == {'Cu': 1}
    assert (
        start('Si') == {'Si': 1}
        and start('Mg', 'O') == {'Mg': 1, 'O': 1}
        and M.starting_moments(['Fe'], {}) == {}
    )
    assert M.starting_moments(['O', 'O'], {'spin': True, 'unpaired': 2}) == {'O': 1}


def test_in_ase():
    """The same through the calculator of ASE, which reads the moments from the atoms."""
    at = Atoms('Si2', cell=BOX, scaled_positions=[[0.1, 0.1, 0.1], [0.1, 0.1, 0.1 + 2.3 / 6.5]], pbc=True)
    at.calc = Engine({'Si': SOURCE}, 'PBE', 130, (1, 1, 1), smearing=0.05, accuracy=1e-8)
    assert at.get_potential_energy() and at.calc.get_number_of_spins() == 1 and at.calc.holds == 2
    at.set_initial_magnetic_moments([1, 1])
    calc = at.calc
    assert at.get_potential_energy() == pytest.approx(
        molecule().ground_state()[1]['energy'] * HARTREE, abs=1e-5
    )
    assert calc.get_number_of_spins() == 2 and calc.holds == 1
    assert calc.get_magnetic_moment() == pytest.approx(2, abs=1e-6)
    assert calc.get_magnetic_moments() == pytest.approx([1, 1], abs=1e-3)
    f = [calc.get_occupation_numbers(0, s, raw=True).sum() for s in (0, 1)]
    assert f == pytest.approx([5, 3]) and calc.get_eigenvalues(0, 0)[4] < calc.get_eigenvalues(0, 1)[3]
