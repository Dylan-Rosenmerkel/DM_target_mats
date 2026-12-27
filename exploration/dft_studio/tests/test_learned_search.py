"""Atoms at rest and ways between two places, found with learned forces: DFT is played by fast models whose answers are known."""

from types import SimpleNamespace

import numpy as np
import pytest
from ase.build import bulk, molecule
from ase.calculators.emt import EMT
from ase.optimize import BFGS
from ase.spacegroup import crystal
from ase.spacegroup.symmetrize import check_symmetry

from studio import structures as S
from studio.engines import gpaw, gpaw_goals, gpaw_pieces, learned_search
from studio.engines.downhill import Downhill
from studio.engines.learned_search import Correction, Search, even, largest


def with_symmetries(calc, found):
    """A calculator that lists its symmetries where GPAW does."""
    calc.dft = SimpleNamespace(ibzwfs=SimpleNamespace(ibz=SimpleNamespace(symmetries=found)))
    return calc


def identity(at):
    return SimpleNamespace(rotation_scc=[np.eye(3, dtype=int)], atommap_sa=[np.arange(len(at))])


def asker(count):
    calc = EMT()

    def ask(at):
        count.append(1)
        at = at.copy()
        at.calc = calc
        return at.get_potential_energy(), at.get_forces()

    return ask


@pytest.fixture
def crowded():
    """Aluminium with one copper atom squeezed in off centre: far from rest."""
    at = bulk('Al', cubic=True) * (2, 2, 2)
    at.append('Cu')
    at.positions[-1] = [2.025, 0.3, 0.2]
    return at


def test_correction_repeats_the_answers_and_has_the_right_slope():
    random = np.random.default_rng(0)
    X = 0.3 * random.normal(size=(5, 4, 3))
    energy = lambda x: np.sin(2 * x[0, 0]) + x[1, 1] * x[2, 2] + 0.3 * np.cos(x[3, 0])  # noqa: E731

    def forces(x):
        out = np.zeros((4, 3))
        out[0, 0], out[1, 1], out[2, 2], out[3, 0] = (
            -2 * np.cos(2 * x[0, 0]),
            -x[2, 2],
            -x[1, 1],
            0.3 * np.sin(x[3, 0]),
        )
        return out

    c = Correction(noise=1e-4, energy_noise=1e-5)
    c.fit(X, [energy(x) for x in X], [forces(x) for x in X])
    for x in X:
        E, F = c(x)
        assert pytest.approx(energy(x), abs=1e-4) == E and np.abs(F - forces(x)).max() < 1e-3
    x, h = X[0] + 0.05, 1e-5
    slope = np.zeros((4, 3))
    for i in np.ndindex(4, 3):
        step = np.zeros((4, 3))
        step[i] = h
        slope[i] = (c(x - step)[0] - c(x + step)[0]) / (2 * h)
    assert np.abs(c(x)[1] - slope).max() < 1e-7
    # Between the answers it is better than the nearest of them
    assert abs(c(x)[0] - energy(x)) < 0.1 * abs(energy(x) - energy(X[0]))


def test_rest_is_the_same_place_in_fewer_questions(crowded):
    count, plain = [], crowded.copy()
    search = Search(asker(count), ['Al', 'Cu'], 0.01)
    energy, forces, done = search.rest(crowded, 0.01)
    assert done and largest(forces) < 0.01 and len(count) == search.calls
    plain.calc = EMT()
    slow = BFGS(plain, logfile=None)
    slow.run(fmax=0.01, steps=200)
    assert energy == pytest.approx(plain.get_potential_energy(), abs=1e-3)
    assert search.calls < 0.6 * slow.nsteps


def test_a_search_that_may_not_ask_enough_says_so(crowded):
    assert Search(asker([]), ['Al', 'Cu'], 0.01).rest(crowded, 1e-4, steps=2)[2] is False


def test_symmetry_survives_the_search():
    """The two atoms next to a gap in a chain of planes move, everything else follows by symmetry; rounding errors must not add up."""
    at = bulk('Cu', cubic=True) * (2, 2, 2)
    del at[0]
    s = check_symmetry(at, 1e-5)
    maps = []
    x = at.get_scaled_positions()
    # Columns act on the left here; `even` takes rows on the right, as GPAW does
    for u, t in zip(s.rotations, s.translations):
        d = (x @ u.T + t)[:, None] - x[None]
        maps.append(np.argmin(np.abs(d - np.round(d)).sum(axis=2), axis=1))
    tidy = even(at.cell[:], [u.T for u in s.rotations], maps)
    search = Search(asker([]), ['Cu'], 0.01)
    assert search.rest(at, 0.01, tidy)[2]
    after = check_symmetry(at, 1e-7)
    assert after.number == s.number and len(after.rotations) == len(s.rotations)
    forces = np.random.default_rng(0).normal(size=(len(at), 3))
    once = tidy(forces)
    assert np.allclose(tidy(once), once) and largest(once) < largest(forces)


def test_value_tells_answers_from_guesses(crowded):
    search = Search(asker([]), ['Al', 'Cu'], 0.05)
    energy, forces = search.question(crowded)
    assert search.value(crowded)[0] == energy and search.value(crowded)[2] is True
    other = crowded.copy()
    other.positions[-1] += 0.05
    assert search.value(other)[2] is False


def test_files_of_a_job_find_each_other():
    files = gpaw.modules('from learned_search import Search, even')
    assert set(files) == {'bonds.py', 'downhill.py', 'learned_forces.py', 'learned_search.py'}
    assert set(gpaw.modules('from downhill import Downhill')) == {
        'bonds.py',
        'downhill.py',
    } and not gpaw.modules('import os')
    assert (
        'from learned_forces import Model' in files['learned_search.py']
        and 'from .' not in files['learned_search.py']
    )
    assert learned_search.QUESTIONS > 20


def test_plain_steps_finish_what_the_model_cannot(crowded, monkeypatch):
    monkeypatch.setattr(learned_search, 'PATIENCE', 2)
    seen, search = [], Search(asker([]), ['Al', 'Cu'], 0.05)
    energy, forces, done = search.rest(crowded, 0.05, each=lambda E, F: seen.append(E))
    assert done and largest(forces) < 0.05 and energy == seen[-1] and search.calls > 3
    assert EMT().get_potential_energy(crowded) == pytest.approx(energy)


@pytest.mark.parametrize('learn', [True, False])
def test_the_script_of_a_relaxation(learn, crowded, tmp_path, monkeypatch):
    """The text that GPAW runs, with a fast model in its place."""
    monkeypatch.chdir(tmp_path)
    job = {
        'goal': 'relax',
        'params': {'fmax': 0.05, 'options': {'learn': learn}},
        'structure': S.to_dict(crowded),
    }
    assert gpaw_goals.learns(job) is learn
    text = gpaw_goals.relax(
        job['params'], job['structure'], job['params']['options'], None, SimpleNamespace(job=job)
    )
    out, calcs = {}, []

    class Counted(EMT):
        def calculate(self, *a):
            calcs.append(1)
            super().calculate(*a)

        def get_number_of_electrons(self):
            return 99

        def get_number_of_spins(self):
            return 1

    def attach(at):
        at.calc = with_symmetries(Counted(), identity(at))
        return at.calc

    space = {
        'np': np,
        'atoms': crowded,
        'attach': attach,
        'Downhill': Downhill,
        'progress': lambda *a: None,
        'save': lambda **k: out.update(k),
        'broadcast': lambda x, _: x,
        'world': SimpleNamespace(rank=0),
        'Search': learned_search.Search,
        'even': even,
        'eigenvalues': lambda calc: (None, None),
        'edges': lambda *a: {},
        'fermi_level': lambda calc: 0.0,
    }
    exec(text, space)
    frames = out['relax']['frames']
    assert out['converged'] is True and frames[-1]['fmax'] < 0.05 and frames[0]['fmax'] > 1
    assert out['energy_eV'] == pytest.approx(frames[-1]['e'])
    # The lowest place, and how far from it this target may leave the atoms
    assert 1.643 < out['energy_eV'] < 1.643 + 0.02
    assert not learn or len(calcs) == len(frames)  # nothing is computed twice


def test_steps_keep_screw_axes():
    """Quartz has a screw axis. GPAW stops when a step breaks a symmetry it found at the start."""
    symmetry = pytest.importorskip('gpaw.new.symmetry')
    quartz = crystal(
        ['Si', 'O'],
        [(0.47, 0, 0), (0.413, 0.266, 0.119)],
        spacegroup=152,
        cellpar=[4.91, 4.91, 5.40, 90, 90, 120],
    )
    found = symmetry.create_symmetries_object(quartz, symmorphic=False)
    assert len(found) > len(symmetry.create_symmetries_object(quartz))  # some have a shift
    quartz.calc = with_symmetries(EMT(), found)
    quartz.calc.get_potential_energy = lambda at: 0.0
    space = {'even': even}
    exec(gpaw_pieces.TIDY, space)
    push = np.random.default_rng(1).normal(size=(len(quartz), 3))
    to_cell = np.linalg.inv(quartz.cell[:])
    with pytest.raises(symmetry.SymmetryBrokenError):
        found.check_positions((quartz.positions + 0.05 * push) @ to_cell)
    even_push = space['tidy'](quartz, quartz.calc)(push)
    assert abs(even_push).max() > 0.01
    found.check_positions((quartz.positions + 0.05 * even_push) @ to_cell)


def test_forces_that_turn_a_molecule_are_left_out():
    x = np.array([[0.0, 0, 0.38], [0.94, 0, 0], [-0.47, 0.81, 0], [-0.47, -0.81, 0]])
    inner = x - x.mean(axis=0)  # stretches it, without moving or turning it
    turn = np.cross([0.3, -0.2, 0.5], inner) + [0.1, 0.2, 0.3]
    assert np.allclose(learned_search.without_turn(x, turn), 0)
    assert np.allclose(learned_search.without_turn(x + 5, inner + turn), inner)
    # a molecule in a line has no turn about itself
    line = np.array([[0, 0, 0.0], [0, 0, 1.1], [0, 0, 2.3]])
    along = np.array([[0, 0, 1.0], [0, 0, 0], [0, 0, -1.0]])
    assert np.allclose(learned_search.without_turn(line, along + [1, 0, 0]), along)


def test_who_learns():
    job = lambda at, **p: {'params': p, 'structure': S.to_dict(at)}  # noqa: E731
    box = molecule('H2O', vacuum=4)
    box.pbc = True
    assert gpaw_goals.learns(job(bulk('Si'))) and not gpaw_goals.learns(job(bulk('Si'), relax_cell=True))
    assert not gpaw_goals.learns(job(box)) and gpaw_goals.learns(job(box, options={'learn': True}))
