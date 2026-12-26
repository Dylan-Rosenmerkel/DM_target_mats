"""The processes that share the momenta of a crystal. They may not change a number, and they may not outlive the calculation."""

import gc
import os
import pickle

import numpy as np
import pseudo_files
import pytest

from studio.planewave import functionals
from studio.planewave.calculation import Calculation
from studio.planewave.crystal import BOHR, Crystal
from studio.planewave.forces import forces
from studio.planewave.helpers import Helpers
from studio.planewave.pseudo import Pseudo
from studio.planewave.scf import Points, ground_state
from studio.planewave.stress import missing, stress

DIAMOND = 5.13 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
CENTRED = [[-0.125] * 3, [0.125] * 3]
CROOKED = [
    [0.01, 0, 0],
    [0.26, 0.23, 0.27],
    [0.52, 0.61, 0.4],
]  # two atoms alone always have an inversion centre
KINETIC = 'MGGA_X_R2SCAN+MGGA_C_R2SCAN'  # needs the density of the kinetic energy
KINDS = {  # atoms, spin-orbit coupling, Hubbard U in Hartree, functional, smearing in Hartree
    'insulator': (CENTRED, False, 0, 'PBE', 0),
    'without symmetry': (CROOKED, False, 0, 'PBE', 0),
    'smearing': (CENTRED, False, 0, 'LDA', 0.02),
    'spinors': (CROOKED, True, 0, 'PBE', 0),
    'Hubbard U': (CROOKED, False, 0.1, 'PBE', 0),
    'kinetic energy': (CENTRED, False, 0, KINETIC, 0),
}


@pytest.fixture(scope='module', autouse=True)
def functions_of_this_file():
    """The helpers have to find them."""
    with pytest.MonkeyPatch.context() as m:
        m.setenv('PYTHONPATH', os.path.dirname(__file__), prepend=os.pathsep)
        yield


@pytest.fixture(scope='module')
def helpers(functions_of_this_file):
    h = Helpers(3)
    yield h
    h.close()


@pytest.fixture(scope='module')
def files(tmp_path_factory):
    """The file without and with spin-orbit coupling."""
    d = tmp_path_factory.mktemp('files')
    return [
        Pseudo(pseudo_files.write(d / f'{name}.upf', coupling=x, orbitals=True))
        for name, x in (('plain', None), ('coupled', -0.05))
    ]


def has_ended(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return True
    return False


# ---------------------------------------------------------------- the same numbers
@pytest.mark.parametrize('kind', KINDS)
def test_helpers_change_nothing(files, helpers, kind):
    places, spinor, U, functional, width = KINDS[kind]
    c = Crystal(
        DIAMOND,
        places,
        [files[spinor]] * len(places),
        7.0,
        spinor=spinor,
        U={files[spinor].element: ('3P', U)} if U else None,
    )
    found = []
    for share in (Points, helpers.points):
        r = ground_state(
            c, (2, 2, 3), functional=functionals.functional(functional), width=width, tol=1e-10, share=share
        )
        assert r['converged']
        found.append((r['energy'], r['bands'], r['density'], forces(c, r), stress(c, r), missing(c, r)))
    for x, y, tol in zip(*found, (1e-9, 1e-6, 1e-6, 1e-5, 1e-5, 1e-6)):
        assert np.allclose(x, y, rtol=0, atol=tol)


def test_momenta_are_divided_evenly(files, helpers):
    c = Crystal(DIAMOND, CROOKED, files[:1] * 3, 4.0)
    k, _ = c.kpoints((4, 4, 4))
    points = helpers.points(c, k)
    assert sorted(i for some in points.mine for i in some) == list(range(len(k)))
    # where the states consist of real numbers
    whole = [i for i, x in enumerate(k) if (np.abs(2 * x - np.rint(2 * x)) < 1e-9).all()]
    assert len(whole) == 8
    assert max(abs(len(set(some) & set(whole)) - 8 / 3) for some in points.mine) < 1.5
    assert max(map(len, points.mine)) - min(map(len, points.mine)) <= 1


def count_waves(point, more, by):
    return by * len(point.m) + more


def total_waves(points, more):
    return np.array([sum(len(p.m) for p in points), sum(more)])


def test_results_come_back_in_their_order(files, helpers):
    c = Crystal(DIAMOND, CROOKED, files[:1] * 3, 4.0)
    k, _ = c.kpoints((3, 3, 3))
    more = list(range(len(k)))
    here, there = Points(c, k), helpers.points(c, k)
    assert there.every(count_waves, more, by=10) == here.every(count_waves, more, by=10)
    assert (sum(there.parts(total_waves, more)) == here.parts(total_waves, more)[0]).all()
    assert len(there) == len(here) and (there[3].m == here[3].m).all()
    # fewer momenta than helpers
    assert (
        helpers.points(c, k[:2]).every(count_waves, more[:2], by=1) == here.every(count_waves, more, by=1)[:2]
    )


def test_an_older_crystal_is_sent_again(files, helpers):
    small, large = (Crystal(DIAMOND * s, CROOKED, files[:1] * 3, 4.0) for s in (1, 1.2))
    k, _ = small.kpoints((2, 2, 2))
    a, b = helpers.points(small, k), helpers.points(large, k)
    first = a.every(count_waves, [0] * len(k), by=1)
    assert sum(b.every(count_waves, [0] * len(k), by=1)) > sum(first)
    assert a.every(count_waves, [0] * len(k), by=1) == first


def test_the_crystal_travels_without_its_tables(files):
    c = Crystal(DIAMOND, CENTRED, [files[0]] * 2, 7.0)
    f = c.from_atoms('density')
    whole = c.symmetrise(f)
    assert 'stars' in vars(c)
    again = pickle.loads(pickle.dumps(c))
    assert 'stars' not in vars(again)
    assert np.array_equal(again.from_atoms('density'), f)
    assert np.array_equal(again.symmetrise(f), whole)


# ---------------------------------------------------------------- when something goes wrong
def fails(point):
    raise ValueError(f'no states at {point.k[0]:g}')


def prints(point):
    print('to nobody')  # noqa: T201
    return 1


def leaves(point):
    os._exit(9)


def test_an_error_comes_back_and_the_work_goes_on(files, helpers):
    c = Crystal(DIAMOND, CROOKED, files[:1] * 3, 4.0)
    points = helpers.points(c, [[0.25, 0, 0]] * 5)
    with pytest.raises(RuntimeError, match='ValueError: no states at 0.25') as e:
        points.every(fails)
    assert 'in fails' in str(e.value.__cause__)
    assert points.every(prints) == [1] * 5


def test_a_helper_that_ends_is_noticed(files):
    h = Helpers(2)
    c = Crystal(DIAMOND, CROOKED, files[:1] * 3, 4.0)
    with pytest.raises(MemoryError, match='has ended'):
        h.points(c, [[0.25, 0, 0]] * 2).every(leaves)
    assert all(has_ended(job.pid) for job in h.jobs)


def test_helpers_end_with_the_calculation(files):
    h = Helpers(2)
    pids = [job.pid for job in h.jobs]
    assert not any(has_ended(pid) for pid in pids)
    del h
    gc.collect()
    assert all(has_ended(pid) for pid in pids)


# ---------------------------------------------------------------- in a whole calculation
def calculation(cores, kpts):
    return Calculation(
        DIAMOND * BOHR,
        [('Si', *x) for x in CROOKED[:2]],
        {'Si': pseudo_files.SOURCE},
        'PBE',
        150,
        kpts,
        cores=cores,
    )


def test_who_shares_the_work(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for cores, kpts, wanted in ((1, (3, 3, 3), False), (2, (1, 1, 1), False), (2, (2, 2, 2), True)):
        q = calculation(cores, kpts)
        share = q._share(q.crystal(), kpts)
        assert (q.helpers is not None) == wanted
        assert (share is Points) != wanted


def test_a_relaxation_with_helpers(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    found = []
    for cores in (1, 2):
        q = calculation(cores, (2, 2, 2))
        q.relax(0.01, steps=8)
        assert q.results['relaxed']
        found.append(q.results)
    assert found[0]['energy_eV'] == pytest.approx(found[1]['energy_eV'], abs=1e-6)
    assert np.allclose(found[0]['frames'][-1]['pos'], found[1]['frames'][-1]['pos'], atol=1e-5)
