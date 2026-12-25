"""Spin-orbit coupling in our own plane-wave engine. The files hold an exaggerated coupling (pseudo_files.py); the reference numbers come from Quantum
ESPRESSO 7.6 with the same file, cutoff and momenta."""

import json
import os

import numpy as np
import pseudo_files
import pytest

from studio.planewave import lapack
from studio.planewave.crystal import HARTREE, Crystal
from studio.planewave.forces import forces
from studio.planewave.pseudo import Pseudo, harmonics, spin_orbit
from studio.planewave.reduced import Reduced
from studio.planewave.scf import Momentum, ground_state, lowest

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, 'planewave_reference.json'), encoding='utf-8') as f:
    SHAPE = json.load(f)['without symmetry']
with open(os.path.join(HERE, 'planewave_more.json'), encoding='utf-8') as f:
    REFERENCE = json.load(f)
DIAMOND = 5.13 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
MEV = 1e-3 / HARTREE
X = -0.05


@pytest.fixture(scope='module')
def coupled(tmp_path_factory):
    return Pseudo(pseudo_files.write(tmp_path_factory.mktemp('files') / 'so.upf', coupling=X))


def diamond(p, spinor=True, cutoff=10.0, **more):
    return Crystal(DIAMOND, [[0, 0, 0], [0.25] * 3], [p, p], cutoff, spinor=spinor, **more)


@pytest.mark.parametrize('l', [0, 1, 2, 3])
def test_the_operator(l):
    """L.s has the values l (2l + 2 times, for j = l + 1/2) and -(l + 1) (2l times), and turns with the crystal."""
    A = spin_orbit(l)
    assert np.allclose(A, A.conj().T)
    assert np.allclose(np.linalg.eigvalsh(A), [-(l + 1)] * 2 * l + [l] * (2 * l + 2) if l else [0, 0])
    # a turn by 0.7 around the axis (1, 2, 2)/3, for the harmonics and for the spin
    axis, angle = np.array([1, 2, 2]) / 3, 0.7
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    R = np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K
    v = np.random.default_rng(1).normal(size=(40, 3))
    turn = np.linalg.lstsq(harmonics(l, v).T, harmonics(l, v @ R.T).T, rcond=None)[0].T
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    U = np.cos(angle / 2) * np.eye(2) - 1j * np.sin(angle / 2) * np.tensordot(axis, pauli, axes=1)
    both = np.kron(U, turn)
    assert np.allclose(both @ A @ both.conj().T, A)


def test_strengths_of_the_projectors(coupled, tmp_path):
    plain = Pseudo(pseudo_files.write(tmp_path / 'plain.upf'))
    assert np.allclose(coupled.strengths(0), plain.strengths(0))
    # both total angular momenta have the same two projectors
    same, D = np.kron(np.eye(3), np.kron(np.eye(2), [[1, 1]])), plain.strengths(1)[:2, :2]
    assert np.allclose(same @ coupled.strengths(1) @ same.T, plain.strengths(1))  # the average over the spins
    same = np.kron(np.eye(2), same)
    e = np.linalg.eigvalsh(same @ coupled.strengths(1, spinor=True) @ same.T)
    want = np.concatenate([np.repeat(np.linalg.eigvalsh(D) * f, n) for f, n in ((1 + X, 4), (1 - 2 * X, 2))])
    assert np.allclose(np.sort(e), np.sort(want))


def test_agrees_with_quantum_espresso(coupled):
    q, want = SHAPE, REFERENCE['spin-orbit']
    c = Crystal(q['cell'], q['at'], [coupled] * len(q['at']), 12.0, spinor=True, symmetry=False)
    r = ground_state(c, (2, 2, 2), tol=1e-11)
    assert r['converged'] and len(r['k']) == want['points']
    assert r['energy'] == pytest.approx(want['energy'], abs=0.002 * MEV)
    assert np.allclose(np.sort(r['bands'].ravel())[::3], want['bands'], rtol=0, atol=0.05 * MEV)
    assert np.allclose(forces(c, r), want['forces'], rtol=0, atol=1e-5)


def test_states_come_in_pairs_and_split(coupled):
    """Diamond has an inversion centre: every state is double. At zero momentum the coupling splits the top of the filled bands into four and two."""
    c = diamond(coupled)
    r = ground_state(c, (2, 2, 2), tol=1e-9)
    assert np.allclose(r['bands'][:, ::2], r['bands'][:, 1::2], atol=1e-6)
    p = Momentum(c, np.zeros(3))
    p.set(r['V'])
    e = lowest(p, 8, None, 1e-7)[0]
    assert np.ptp(e[2:6]) < 1e-6 and np.ptp(e[6:8]) < 1e-6 and e[6] - e[5] > 0.005


def test_no_coupling_is_the_calculation_without_spin(tmp_path):
    """With equal strengths for both total angular momenta nothing may change, except that every state holds one electron."""
    p = Pseudo(pseudo_files.write(tmp_path / 'none.upf', coupling=0.0))
    one, two = (ground_state(diamond(p, spinor=s), (2, 2, 2), tol=1e-11) for s in (False, True))
    assert two['energy'] == pytest.approx(one['energy'], abs=1e-8)
    assert np.allclose(two['bands'], np.repeat(one['bands'], 2, axis=1), atol=1e-6)


def test_forces_are_the_slope_of_the_energy(coupled):
    q = SHAPE
    direction, h = np.array([0.3, -0.5, 0.8]), 0.004

    def at(step):
        x = np.array(q['at'])
        x[1] += step * direction @ np.linalg.inv(q['cell'])
        c = Crystal(q['cell'], x, [coupled] * 2, 12.0, spinor=True)
        return c, ground_state(c, (1, 1, 1), tol=1e-13)

    c, r = at(0)
    slope = (at(h)[1]['energy'] - at(-h)[1]['energy']) / (2 * h)
    assert -forces(c, r)[1] @ direction == pytest.approx(slope, abs=3e-6)


def test_start_from_the_crystal_without_coupling(coupled):
    """The density and the states carry over, and the answer is that of a run from the free atoms."""
    plain = diamond(coupled, spinor=False)
    first = ground_state(plain, (2, 2, 2), tol=1e-7)
    c = diamond(coupled, symmetry=plain)
    names = ('crystal', 'density', 'kinetic', 'k', 'waves', 'states')
    fast = ground_state(c, (2, 2, 2), tol=1e-10, before={x: first[x] for x in names})
    slow = ground_state(c, (2, 2, 2), tol=1e-10)
    assert fast['energy'] == pytest.approx(slow['energy'], abs=1e-8)
    assert fast['steps'] < slow['steps']


def test_bands_from_the_reduced_basis(coupled):
    c = diamond(coupled, cutoff=20.0)
    r = ground_state(c, (2, 2, 2), tol=1e-9)
    b = Reduced(c, r['V'], 12)
    for k in np.random.default_rng(3).random((3, 3)):
        p = Momentum(c, k)
        p.set(r['V'])
        exact = lowest(p, 12, None, 1e-6)[0]
        assert np.allclose(b.solve(k[None])[0], exact, atol=0.5 * MEV)


@pytest.mark.parametrize('found', [True, False])
@pytest.mark.parametrize('kind', [float, complex])
def test_lapack(kind, found, monkeypatch):
    """The routines that are called without Python's lock, and what takes their place where they are not found, against numpy."""
    if not found:
        monkeypatch.setattr(lapack, '_routine', lambda *a: None)
    else:
        assert lapack._routine('cython_lapack', 'zheevr', 23) is not None
    rng = np.random.default_rng(5)
    A = rng.normal(size=(60, 60)) + (1j * rng.normal(size=(60, 60)) if kind is complex else 0)
    H = (A + A.conj().T).astype(kind)
    before = H.copy()
    e, y = lapack.lowest_eigenpairs(H, 7)
    assert np.allclose(H, before) and np.allclose(e, np.linalg.eigvalsh(H)[:7])
    assert np.allclose(H @ y, y * e) and np.allclose(y.conj().T @ y, np.eye(7))
    c = np.linalg.cholesky(A.conj().T @ A + np.eye(60)).astype(kind)
    x = rng.normal(size=(9, 60)).astype(kind)
    assert np.allclose(lapack.divide_right(x, c) @ c.conj().T, x)


@pytest.mark.parametrize('shift', [(0, 0, 0), (1, 1, 1), (1, 0, 0)])
@pytest.mark.parametrize('size', [(3, 3, 3), (4, 4, 4), (4, 3, 2)])
def test_momenta_that_symmetry_leaves(coupled, size, shift):
    """Their weights add up to one, and a sum over them is the sum over the whole grid for a function with the symmetry of the crystal."""
    c = diamond(coupled)
    k, w = c.kpoints(size, shift)
    grid = np.stack(np.meshgrid(*[np.arange(n) for n in size], indexing='ij'), -1).reshape(-1, 3)
    every = (grid + np.array(shift) / 2) / size
    # sums over the twelve shortest vectors between equal atoms have the symmetry of the crystal
    near = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, -1, 0], [1, 0, -1], [0, 1, -1]])

    def f(q):
        g = np.cos(2 * np.pi * q @ near.T).sum(axis=1)
        return g + g**2 + g**3

    assert w.sum() == pytest.approx(1) and len(k) < len(every)
    assert w @ f(k) == pytest.approx(f(every).mean(), abs=1e-12)
