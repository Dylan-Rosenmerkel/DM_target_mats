"""The start of a cycle from earlier arrangements of the atoms (planewave/history.py). Two or three silicon atoms at a low cutoff."""

import json

import numpy as np
import pytest
from pseudo_files import SOURCE, write

from studio.planewave import calculation as program
from studio.planewave import history, scf
from studio.planewave.calculation import Calculation
from studio.planewave.crystal import BOHR, HARTREE, Crystal
from studio.planewave.forces import forces
from studio.planewave.history import SETTINGS, STEEP, STRAINED, USUAL, History, Rooms, lessons, weights
from studio.planewave.pseudo import Pseudo
from studio.planewave.scf import carried, ground_state

CELL = 10.26 / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)
FCC = CELL * BOHR
EV = 1 / HARTREE


@pytest.fixture(scope='module')
def silicon():
    return Pseudo(SOURCE)


@pytest.fixture
def calculation(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    def make(**more):
        given = {'functional': 'PBE', 'cutoff': 220, 'kpts': (2, 2, 2), 'smearing': 0.02, 'accuracy': 1e-7}
        return Calculation(
            FCC, [('Si', 0, 0, 0), ('Si', 0.25, 0.25, 0.25)], {'Si': SOURCE}, **{**given, **more}
        )

    return make


def way(t):
    """The second atom goes round, and the third back and forth."""
    turn = np.array([np.cos(3 * t), np.sin(3 * t), np.sin(2 * t)])
    return np.array([[0, 0, 0], 0.25 + 0.02 * turn, [0.61, 0.52, 0.83 + 0.015 * np.sin(t)]])


def error(c, f):
    """Electrostatic energy of a density (Hartree)."""
    return float((c.volume * 2 * np.pi * np.abs(f[1:]) ** 2 / c.g2[1:]).sum())


def test_weights():
    """They add up to 1, choose the arrangement itself where it is known, and follow a function that is smooth."""
    x = np.array([[0.0, 0], [0.1, 0.05], [0.2, 0.12], [0.3, 0.2], [0.4, 0.27], [0.5, 0.36], [0.6, 0.44]])
    D = ((x[:, None] - x) ** 2).sum(-1)
    y = np.sin(3 * x[:, 0]) + x[:, 1] ** 2
    for setting in SETTINGS:
        w = weights(D, 6, range(6), setting)
        assert w.sum() == pytest.approx(1, abs=1e-6)
    assert np.allclose(weights(D, 2, range(6), (0.5, 1e-11)), np.eye(6)[2], atol=0.01)
    chosen, miss = lessons(D[:6, :6], np.outer(y, y)[:6, :6])
    assert abs(weights(D, 6, range(6), chosen) @ y[:6] - y[6]) < 0.1 * np.diff(y).mean()
    assert 0 < miss < (y[5] - y[4]) ** 2
    two = np.array([[4.0, 5], [5, 7]])  # as long as there is no choice: how far the two are from each other
    assert lessons(D[:2, :2], two) == (USUAL, 1.0)


@pytest.mark.parametrize('width', [0.0, 0.01])
def test_a_walk(silicon, width):
    """Atoms that move in small steps: the density is known in advance, one or two solutions are enough, and the answer is that of a fresh start."""
    past, steps = History(), []
    given = {'tol': 1e-9, 'width': width, 'smearing': 'cold'}
    cell = CELL * 1.1
    for t in 0.04 * np.arange(8):
        c = Crystal(cell, way(t), [silicon] * 3, 10.0)
        r = ground_state(c, (2, 1, 1), before=past if past.last else None, look=not past.last, **given)
        steps.append(r['steps'])
        past.keep(r)
    c = Crystal(cell, way(0.32), [silicon] * 3, 10.0)
    k = c.kpoints((2, 1, 1))[0]
    points = [scf.Momentum(c, x, twins=True) for x in k]
    assert min(p.dimension for p in points) > scf.FULL
    fresh = ground_state(c, (2, 1, 1), **{**given, 'tol': 1e-12})
    (rho,), _, states, expected = past.start(c, points)
    (plain,) = carried(c, points, past.last)[0]
    assert error(c, rho - fresh['density']) < 1e-3 * error(c, plain - fresh['density'])
    assert 0 < expected < 1e-3 * error(c, plain - fresh['density'])
    filled = 6
    for p, x, y in zip(points, states, fresh['states']):
        overlap = np.linalg.svd(scf.orthonormal(x[:, :filled]).conj().T @ p.own(y)[:, :filled])[1]
        if not width:
            assert overlap.min() > 1 - 1e-5
    r = ground_state(c, (2, 1, 1), before=past, look=False, **given)
    assert max(*steps[5:], r['steps']) <= 2 < steps[0]
    assert r['energy'] == pytest.approx(fresh['energy'], abs=1e-7)
    assert np.allclose(forces(c, r), forces(c, fresh), rtol=0, atol=2e-5)


def test_a_centre_that_moves(calculation):
    """Two atoms always have an inversion centre between them, and it goes with them. What the mixing has learned is taken over with the symmetry of the
    new crystal. Without that the total energy was wrong by 0.01 meV, although the density was right."""
    given = {'kpts': (3, 3, 3), 'cutoff': 400}
    run, centres, rng = calculation(accuracy=1e-6, **given), [], np.random.default_rng(2)
    start = np.array([[0, 0, 0], [0.25, 0.25, 0.25]])
    for i in range(5):
        places = start + 0.004 * i * rng.normal(size=(2, 3))
        c = run.crystal(1.007 * FCC, places)
        for pair in run.past.pairs_for(c):
            assert all(np.allclose(c.symmetrise(x), x, rtol=0, atol=1e-12) for x in pair)
        r = run.solve(c)
        centres.append(c.moved)
        kinetic = 0.0  # and the projectors, from the states themselves
        for p, x, w, f in zip(r['points'], r['states'], r['weights'], r['occupations']):
            kinetic += w * f @ (p.kinetic[:, None] * abs(x) ** 2).sum(axis=0)
            kinetic += p.projectors.energy(x * np.sqrt(w * f))
        assert r['parts']['single'] == pytest.approx(kinetic, abs=2e-6 * EV)
    assert np.abs(np.diff(centres, axis=0)).max() > 1e-3
    fresh = calculation(accuracy=1e-10, **given)
    assert r['energy'] == pytest.approx(
        fresh.solve(fresh.crystal(1.007 * FCC, places))['energy'], abs=2e-6 * EV
    )


def test_what_belongs_together(calculation, monkeypatch):
    """Another cutoff, or another place of an inversion centre, begins a new history; another cell does not. There is a limit on the memory."""
    run = calculation()
    sizes = []
    for change in ({}, {'cell': 1.01 * FCC}, {'cell': 1.02 * FCC}, {'cutoff': 250 * EV}):
        run.solve(run.crystal(**change))
        sizes.append(len(run.past))
    assert sizes == [1, 2, 3, 1]
    assert run.past.densities.shape == run.past.projectors.shape == (1, 1)
    # as many as the filled states: the projector on them
    assert run.past.projectors[0, 0] == pytest.approx(2 * 4, abs=1e-3)
    monkeypatch.setattr(history, 'MEMORY', 1)
    run.solve(run.crystal(cutoff=250 * EV, cell=1.01 * FCC))
    assert len(run.past) == 1


def test_the_next_volume(calculation):
    """Cells of different size: another number of plane waves each time."""
    run, steps = calculation(kpts=(3, 3, 3)), []
    for s in (0.98, 0.99, 1.0, 1.01, 1.02):
        r = run.solve(run.crystal(FCC * s))
        steps.append(r['steps'])
    assert 2 * max(steps[3:]) <= steps[0]
    fresh = calculation(kpts=(3, 3, 3), accuracy=1e-10)
    assert r['energy'] == pytest.approx(fresh.solve(fresh.crystal(FCC * 1.02))['energy'], abs=1e-6 * EV)


def test_a_level_that_the_start_does_not_know(calculation):
    """An empty level takes the place of a filled one in all that is remembered. The search for the gap finds the lower one."""
    run, said = calculation(cutoff=400, accuracy=1e-5), []
    run.say = said.append
    for i in range(3):
        r = run.solve(run.crystal(FCC * (1 + 0.004 * i)))
    assert not any('come down' in x for x in said)
    p = r['points'][0]
    assert p.dimension > scf.FULL
    p.set(r['V'])
    x = scf.lowest(p, 10)[1]
    for one in run.past.past:
        one['starts'][0] = scf.states_from(one['crystal'], p, r['crystal'], p.m, x[:, [0, 1, 2, 9]]).astype(
            np.float32
        )
    # nothing in the start tells of the fourth level, and nobody looks for it
    run.rooms.seen.clear()
    r = run.solve(run.crystal(FCC * 1.012))
    assert sum('come down' in x for x in said) == 1 and not run.metal
    fresh = calculation(cutoff=400, accuracy=1e-10)
    assert r['energy'] == pytest.approx(fresh.solve(fresh.crystal(FCC * 1.012))['energy'], abs=1e-5 * EV)


def test_how_long_a_gap_lasts(silicon):
    """No atom may have gone so far that a level could have crossed the gap."""
    rooms, places = Rooms(), np.array([[0, 0, 0], [0.25, 0.25, 0.25]])
    c = Crystal(CELL, places, [silicon] * 2, 5.0)
    assert rooms.left(c, [0, 0, 0]) == -np.inf
    rooms.note(c, [0, 0, 0], 0.1)
    assert rooms.left(c, [0, 0, 0]) == pytest.approx(0.1)
    assert (
        rooms.left(c, [0.5, 0, 0])
        == rooms.left(Crystal(CELL, places, [silicon] * 2, 6.0), [0, 0, 0])
        == -np.inf
    )
    other = places + [[0, 0, 0], [1 + 0.002, 0, 0]]  # an image of the atom, a little further on
    far = 0.002 * np.linalg.norm(CELL[0])
    assert rooms.left(Crystal(CELL, other, [silicon] * 2, 5.0), [0, 0, 0]) == pytest.approx(0.1 - STEEP * far)
    strained = Crystal(CELL * 1.003, places, [silicon] * 2, 5.0)
    assert rooms.left(strained, [0, 0, 0]) == pytest.approx(0.1 - STRAINED * 0.003)


def test_threads_that_report_at_the_same_time(calculation):
    """Each says how far it is through the same file, and none may take it away from another."""
    run = calculation(cores=4)
    list(run.each(lambda i: run.progress(i, 2000, 'Curvature'), range(2000)))
    with open('progress.json', encoding='utf-8') as f:
        assert json.load(f)['total'] == 2000


@pytest.mark.parametrize('U', [0, 3.0])
def test_a_crystal_that_turns_out_to_have_no_gap(calculation, tmp_path, monkeypatch, U):
    """The cycle with a smearing goes on from what the one for insulators has found. Not with a Hubbard U: there a wrong filling keeps itself alive."""
    seen, solve = [], program.ground_state
    monkeypatch.setattr(program, 'ground_state', lambda *a, **k: seen.append(k['before']) or solve(*a, **k))
    file = write(tmp_path / 'Si.upf', orbitals=True)
    given = {'smearing': 0.2, 'hubbard': {'Si': ('3d', U)}}
    atoms = [('Si', 0, 0, 0), ('Si', 0.25, 0.25, 0.25)]
    runs = [Calculation(0.85 * FCC, atoms, {'Si': file}, 'PBE', 220, (2, 2, 2), **given) for _ in (0, 1)]
    runs[1].metal = True  # known from the start: one cycle
    energies = [run.ground_state(with_forces=False)[1]['energy'] * HARTREE for run in runs]
    assert runs[0].metal
    assert [x is None for x in seen] == [True, bool(U), True]
    assert energies[0] == pytest.approx(energies[1], abs=1e-6)


def test_a_cycle_that_gets_nowhere():
    falling = [2.0**-n for n in range(40)]
    assert not any(scf.stale(falling[:n]) for n in range(41))
    slow = [0.8**n for n in range(40)]  # 12 steps gain a factor of 15
    assert not any(scf.stale(slow[:n]) for n in range(41))
    flipping = [1, 0.1, *[0.01, 0.5] * 20]
    assert [scf.stale(flipping[:n]) for n in (16, 17, 18, 30)] == [False, False, True, True]
    late = [1, *[0.5] * 15, 0.1, 0.01, 0.001]  # it has found the way after all
    assert not scf.stale(late)


def test_another_way_after_a_cycle_that_gets_nowhere(calculation, monkeypatch):
    """The cycle for insulators is given up, the one with a smearing takes over. Where there is no other way it goes on."""
    fresh = calculation(smearing=0.02).ground_state(with_forces=False)[1]['energy']
    monkeypatch.setattr(scf, 'stale', lambda errors: len(errors) > 2)
    run, said = calculation(smearing=0), []
    run.say = said.append
    assert run.ground_state(with_forces=False)[1]['energy'] == pytest.approx(fresh, abs=1e-8)
    assert not any('not converged' in x for x in said)
    run, said = calculation(smearing=0.02), []
    run.say = said.append
    energy = run.ground_state(with_forces=False)[1]['energy']
    assert energy == pytest.approx(fresh, abs=2e-6)
    # first as an insulator, then with the smearing; there is nothing after the wide one, and the last starts from it
    assert [x for x in said if 'converged' in x] == [*['not converged after 3 steps'] * 2, *['converged'] * 2]
