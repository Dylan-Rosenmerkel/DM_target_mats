"""The threads that divide the work on one momentum, and the projectors that are made when they are needed. Neither may change a number."""

import gc

import numpy as np
import pseudo_files
import pytest

from studio.planewave import projectors, scf, team
from studio.planewave.crystal import HARTREE, Crystal
from studio.planewave.forces import forces
from studio.planewave.pseudo import Pseudo, harmonics
from studio.planewave.stress import stress
from studio.planewave.team import Team

DIAMOND = 5.13 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
CENTRED = [[-0.125] * 3, [0.125] * 3]
CROOKED = [[0.01, 0, 0], [0.26, 0.23, 0.27], [0.52, 0.61, 0.4]]
KINDS = {  # atoms, momentum, whether the file has spin-orbit coupling, Hubbard U in Hartree
    'real matrix': (CENTRED, [0.1, 0.2, 0.3], False, 0),
    'cosines and sines': (CROOKED, [0, 0, 0], False, 0),
    'cosines and sines at a face': (CROOKED, [0.5, 0, 0], False, 0),
    'complex': (CROOKED, [0.1, 0.2, 0.3], False, 0),
    'spinors': (CROOKED, [0.1, 0.2, 0.3], True, 0),
    'U in a real matrix': (CENTRED, [0.1, 0.2, 0.3], False, 0.2),
    'U with cosines and sines': (CROOKED, [0, 0, 0], False, 0.2),
    'U and spinors': (CROOKED, [0, 0, 0], True, 0.2),
}


@pytest.fixture(scope='module')
def files(tmp_path_factory):
    """The file without and with spin-orbit coupling."""
    d = tmp_path_factory.mktemp('files')
    return [
        Pseudo(pseudo_files.write(d / f'{name}.upf', coupling=x, orbitals=True))
        for name, x in (('plain', None), ('coupled', -0.05))
    ]


@pytest.fixture
def always(monkeypatch):
    """Even the smallest pieces of work are divided."""
    for module in (team, scf, projectors):
        monkeypatch.setattr(module, 'SMALL', 1)


# ---------------------------------------------------------------- the threads
@pytest.mark.parametrize('cores', [1, 3])
def test_a_team_gives_what_one_gives(always, cores):
    t, random = Team(cores), np.random.default_rng(3)
    a, b = (random.normal(size=(101, n)) + 1j * random.normal(size=(101, n)) for n in (20, 13))
    y = random.normal(size=(20, 7))
    assert list(t(lambda x, z: x - z, range(9), range(9, 18))) == [-9] * 9
    assert list(t.momenta(lambda x: x**2, range(9))) == [x**2 for x in range(9)]
    assert np.allclose(t.overlap(a, b), a.conj().T @ b, rtol=0, atol=1e-12)
    assert np.allclose(t.times(a, y), a @ y, rtol=0, atol=1e-12)
    assert np.array_equal(t.columns(lambda x: x * 2, a), a * 2)
    assert np.array_equal(t.rows(lambda x: x[:, ::-1], a), a[:, ::-1])
    for x, want in zip(t.points(lambda x, z: (x + z, x * z), a[:, 0], b[:, 0]), (a + b[:, :1], a * b[:, :1])):
        assert np.array_equal(x, want[:, 0])


@pytest.mark.parametrize('n, step', [(1, 1), (2, 1), (7, 1), (7, 2), (8, 2), (100, 2)])
def test_parts_cover_everything_once(n, step):
    parts = Team(3).ranges(n, step)
    assert np.array_equal(np.concatenate([np.arange(a, b) for a, b in parts]), np.arange(n))
    assert len(parts) <= 3 and all(a % step == 0 for a, _ in parts)


def test_a_task_that_divides_its_work_does_not_wait_for_ever():
    t = Team(2)

    def outer(i):
        assert t.alone
        return sum(t(lambda j: i * j, range(4)))

    assert list(t(outer, range(8))) == [6 * i for i in range(8)]
    assert not t.alone


def test_few_momenta_are_solved_one_after_the_other():
    """So that each of them can use all the processors."""
    t = Team(4)
    for n, alone in ((1, False), (2, False), (3, True), (4, True), (5, False), (8, True), (40, True)):
        assert list(t.momenta(lambda _: t.alone, range(n))) == [alone] * n
    assert (
        list(t.momenta(lambda _: t.alone, range(8), size=1e7)) == [False] * 8
    )  # so large that memory counts
    assert team.together(8, 4, 1e7) and not team.together(8, 4, 1e6) and not team.together(2, 4, 1000)


def test_the_size_of_the_states_is_known_in_advance(files):
    """It decides how the work is shared, before anything is computed."""
    for spinor, bands in ((False, 6), (True, 12)):
        c = Crystal(DIAMOND, CROOKED, [files[spinor]] * 3, 12.0, spinor=spinor)
        point = scf.Momentum(c, [0.1, 0.2, 0.3])
        assert c.size == pytest.approx(bands * point.dimension, rel=0.1)


def test_an_error_in_a_thread_is_not_lost():
    with pytest.raises(ZeroDivisionError):
        list(Team(2)(lambda x: 1 / x, [1, 0]))


# ---------------------------------------------------------------- the projectors
def written_out(c, point):
    """sum B D B^+ between plane waves [spin and wave, spin and wave] from its definition, one atom, angular momentum and pair after the other."""
    q = (point.m + point.k) @ c.reciprocal
    n, size = len(q), np.linalg.norm(q, axis=1)
    out = np.zeros((c.spinor + 1, n, c.spinor + 1, n), complex)
    for p, x in zip(c.kinds, c.places):
        phase = np.exp(-2j * np.pi * (point.m + point.k) @ x)
        for l in set(p.l):
            Y, mine = harmonics(l, q), [i for i, a in enumerate(p.l) if a == l]
            f = [4 * np.pi / np.sqrt(c.volume) * p.projector(i, size) * phase * y for y in Y for i in mine]
            D = p.strengths(l, c.spinor).reshape(c.spinor + 1, len(f), c.spinor + 1, len(f))
            out += np.einsum('ig,aibj,jh->agbh', np.array(f), D, np.conj(f))
    return out.reshape((c.spinor + 1) * n, -1)


@pytest.mark.parametrize('kept', [(True, False), (True,), ()], ids=['both', 'single', 'none'])
@pytest.mark.parametrize('name', KINDS)
def test_projectors(files, always, monkeypatch, name, kept):
    at, k, coupled, U = KINDS[name]
    more = {'U': {'Si': ('3P', U)}} if U else {}
    c = Crystal(DIAMOND, at, [files[coupled]] * len(at), 5.0, spinor=coupled, **more)
    monkeypatch.setattr(projectors, 'BLOCK', 1)  # a piece for each atom
    point = scf.Momentum(c, k, twins=True, team=Team(3), kept=kept)
    assert bool(point.twins) == ('cosines' in name) and c.real_matrix == ('real' in name)
    P = point.projectors
    assert len(P.of_atoms) == (1 if len(kept) == 2 else len(at))

    def as_numbers_of(point, whole):
        """A matrix between plane waves in the numbers that the momentum uses."""
        if point.twins:
            half = point.twins.shares(whole)
            whole = point.twins.shares(half.conj().T).conj().T
        assert point.kind.kind == 'c' or np.abs(whole.imag).max() < 1e-13
        return point.of_kind(whole)

    n, whole = point.dimension, as_numbers_of(point, written_out(c, point))
    diagonal = whole.diagonal().real.copy()
    if point.twins:  # here P gives the mean of the cosine and the sine
        t = point.twins
        diagonal[t.a] = diagonal[t.b] = (diagonal[t.a] + diagonal[t.b]) / 2
    if U:  # potentials of the shells: real ones without spin, and equal at the two atoms that an inversion exchanges
        random, size = np.random.default_rng(2), 6 if coupled else 3
        W = random.normal(size=(len(at), size, size))
        W = W + 1j * random.normal(size=W.shape) if coupled else W
        W = [W[0 if c.real_matrix else i] for i in range(len(at))]
        W = [(w + w.conj().T) / 2 for w in W]
        P.set(W)
        B = np.kron(np.eye(point.parts), c.shells.projectors(point.m, (point.m + point.k) @ c.reciprocal))
        shells = as_numbers_of(point, B @ projectors.assembled(W, coupled) @ B.conj().T)
        whole, diagonal = whole + shells, diagonal + shells.diagonal().real
    x = np.random.default_rng(1).normal(size=(n, 4, 2)) @ (1, 1j)
    x = point.of_kind(x)
    assert np.allclose(P(x), whole @ x, rtol=0, atol=1e-12)
    thin = P(x.astype(point.thin_kind))
    assert thin.dtype == point.thin_kind and np.allclose(thin, whole @ x, rtol=0, atol=1e-5)
    assert P.energy(x) == pytest.approx(np.vdot(x, whole @ x).real, abs=1e-11)
    some = np.array([1, 4, 5, 30])
    both = np.concatenate([some + i * len(point.m) for i in range(point.parts)])
    assert np.allclose(P.matrix(some), whole[np.ix_(both, both)], rtol=0, atol=1e-13)
    assert np.allclose(P.diagonal(), diagonal, rtol=0, atol=1e-13)


# ---------------------------------------------------------------- whole calculations
@pytest.mark.parametrize('coupled', [False, True], ids=['without', 'with spin-orbit coupling'])
def test_the_number_of_threads_changes_nothing(files, always, monkeypatch, coupled):
    c = Crystal(DIAMOND, CROOKED[:2], [files[coupled]] * 2, 8.0, spinor=coupled)
    found = []
    for cores, room in ((1, 1e9), (4, 1e9), (4, 0)):
        monkeypatch.setattr(scf, 'ROOM', room)
        each = Team(cores)
        r = scf.ground_state(c, (2, 1, 1), tol=1e-10, each=each)
        assert r['converged'] and bool(r['points'][0].projectors.pieces[0].held) == (room > 0)
        found.append((r['energy'], r['bands'], forces(c, r, each), stress(c, r, each=each)))
    for other in found[1:]:
        assert other[0] == pytest.approx(found[0][0], abs=1e-9 / HARTREE)
        for a, b, tol in zip(found[0][1:], other[1:], (1e-7, 1e-6, 1e-8)):
            assert np.allclose(a, b, rtol=0, atol=tol)


def test_projectors_are_kept_while_there_is_room(files, monkeypatch):
    c = Crystal(DIAMOND, CENTRED, files[:1] * 2, 8.0)
    waves = np.mean([len(scf.Momentum(c, k).m) for k in np.random.default_rng(0).random((20, 3))])
    size = 24 * waves * 2 * 8  # bytes: 8 projectors for each atom, a complex number in both precisions
    monkeypatch.setattr(scf, 'ROOM', 10.5 * size)
    assert [scf.kept(c, n) for n in (10, 12, 30, 34)] == [(True, False), (True,), (True,), ()]


def test_nothing_of_a_crystal_stays_behind(files):
    """The projectors are most of what a crystal needs. Held by a knot of references they stayed after the crystal was gone, and each process of
    a run with many arrangements of 31 aluminium atoms grew to three times the memory it needs."""
    c = Crystal(DIAMOND, CROOKED, [files[0]] * 3, 6.0)

    def left():
        return sum(type(x).__module__ in (projectors.__name__, scf.__name__) for x in gc.get_objects())

    gc.collect()
    gc.disable()
    try:
        before = left()
        r = scf.ground_state(c, (2, 1, 1), tol=1e-4)
        forces(c, r)
        assert left() > before and len(r['points']) == 2
        del r
        assert left() == before
    finally:
        gc.enable()
