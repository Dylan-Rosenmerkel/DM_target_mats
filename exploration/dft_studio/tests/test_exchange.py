"""Exact exchange in our own plane-wave engine, for hybrid functionals. The reference numbers were computed with Quantum ESPRESSO 7.6 and the same file,
cutoff and momenta, with a plain sum over them."""

import json
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pseudo_files
import pytest

from studio.planewave import exchange, library
from studio.planewave import functionals as F
from studio.planewave.calculation import GPA, Calculation
from studio.planewave.crystal import HARTREE, Crystal
from studio.planewave.exchange import Coulomb, Exchange, ground_state_with_exchange, spin_turn, states_at
from studio.planewave.forces import forces
from studio.planewave.pseudo import Pseudo
from studio.planewave.reduced import Reduced, Wedge
from studio.planewave.scf import START, Momentum, ground_state, lowest
from studio.planewave.stress import strained, stress

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, 'planewave_reference.json'), encoding='utf-8') as f:
    SHAPE = json.load(f)['without symmetry']
with open(os.path.join(HERE, 'planewave_more.json'), encoding='utf-8') as f:
    REFERENCE = json.load(f)
CUBIC = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)
MEV = 1e-3 / HARTREE
UNIT = 29421.02648  # GPa in 1 Hartree/bohr^3
PBE0 = F.functional('PBE0')
libxc = pytest.mark.skipif(library.path('xc') is None, reason='needs libxc')


@pytest.fixture(scope='module')
def silicon():
    return Pseudo(pseudo_files.SOURCE)


@pytest.fixture(scope='module')
def coupled(tmp_path_factory):
    """With an exaggerated spin-orbit coupling."""
    return Pseudo(pseudo_files.write(tmp_path_factory.mktemp('files') / 'so.upf', coupling=-0.05))


def shape(p, **more):
    return Crystal(SHAPE['cell'], SHAPE['at'], [p] * len(SHAPE['at']), 12.0, **more)


def diamond(p, cutoff=8.0, scale=1.0, **more):
    return Crystal(5.13 * scale * CUBIC, [[0, 0, 0], [0.25] * 3], [p, p], cutoff, **more)


# ---------------------------------------------------------------- against Quantum ESPRESSO
@pytest.mark.parametrize('spinor', [False, True], ids=['PBE0', 'PBE0 with spin-orbit coupling'])
def test_agrees_with_quantum_espresso(silicon, coupled, spinor):
    want = REFERENCE['PBE0 with spin-orbit coupling' if spinor else 'PBE0']
    c = shape(coupled if spinor else silicon, spinor=spinor)
    with ThreadPoolExecutor(2) as pool:
        r = ground_state_with_exchange(c, (2, 2, 2), PBE0, tol=3e-10, average=False, each=pool.map)
    assert r['converged'] and len(r['k']) == want['points']
    assert r['energy'] == pytest.approx(want['energy'], abs=0.02 * MEV)
    assert np.allclose(np.sort(r['bands'].ravel())[::3], want['bands'], rtol=0, atol=0.1 * MEV)
    assert np.allclose(forces(c, r), want['forces'], rtol=0, atol=2e-5)


# ---------------------------------------------------------------- functionals with a share of it
def test_a_quarter_of_exact_exchange():
    rho, sigma = np.array([1e-3, 0.02, 0.4]), np.array([1e-7, 1e-4, 0.3])
    whole, mixed = F.functional('PBE'), PBE0
    assert whole.share is None and mixed.share == (0.25, 0, 0)
    x = [f(rho, sigma)[0] - F.lda(rho, sigma) for f in (whole, mixed)]
    s2 = sigma / (2 * (3 * np.pi**2 * rho) ** (1 / 3) * rho) ** 2
    exchange_ = F.CX * rho ** (4 / 3) * F.enhancement('pbe')(s2)
    assert np.allclose(x[0] - x[1], 0.25 * exchange_, rtol=1e-12)
    assert not np.any(F.functional('EXX')(rho, sigma)[:3]) and F.functional('EXX').share == (1, 0, 0)


@libxc
def test_hybrids_of_the_library():
    rho, sigma = np.array([1e-3, 0.02, 0.4]), np.array([1e-7, 1e-4, 0.3])
    assert np.allclose(F.functional('HYB_GGA_XC_PBEH')(rho, sigma)[0], PBE0(rho, sigma)[0], atol=2e-6)
    assert F.functional('HYB_GGA_XC_HSE06').share == (0, 0.25, 0.11)
    assert F.functional('HYB_GGA_XC_HSE06(_beta=0.4)').share == (0, 0.4, 0.11)
    none = F.functional(
        'HYB_GGA_XC_HSE06(_beta=0)'
    )  # without any, PBE is left, but in the form of the exchange hole
    assert none.share is None
    assert np.allclose(none(rho, sigma)[0], F.functional('GGA_X_PBE+GGA_C_PBE')(rho, sigma)[0], rtol=5e-3)
    assert F.functional('HYB_MGGA_X_SCAN0+MGGA_C_SCAN').tau
    for name, why in (
        ('HYB_GGA_XC_HSE06(_x=0.4)', 'has no constant _x'),
        ('HYB_GGA_XC_PBEH+HYB_GGA_XC_HSE06', 'Only one part'),
        ('HYB_GGA_XC_CAMY_B3LYP', 'does not have'),
        ('HYB_GGA_XC_WB97X_V', 'nonlocal'),
    ):
        with pytest.raises(ValueError, match=why):
            F.functional(name)


# ---------------------------------------------------------------- the Coulomb repulsion on a grid of momenta
@pytest.mark.parametrize('full, short', [(1.0, 0.0), (0.0, 1.0), (0.3, 0.5)])
def test_the_average_over_the_cell_of_a_grid(full, short):
    """Averages over the cells fill space without gaps: any smooth function times v is integrated almost exactly by a coarse grid. Here a Gauss
    function, whose integral is known."""
    omega, size, B = (
        0.2,
        (4, 4, 3),
        2 * np.pi * np.linalg.inv(np.array([[7, 0, 0], [2, 6, 0], [1, 1, 8.0]])).T,
    )
    v = Coulomb(B, size, Coulomb.shares(full, short, omega))
    n = np.stack(np.meshgrid(*[np.arange(-8 * s, 8 * s + 1) for s in size], indexing='ij'), -1)
    K = (n / size).reshape(-1, 3) @ B
    a = 0.7
    total = (v(K) * np.exp(-a * (K**2).sum(axis=1))).sum() * abs(np.linalg.det(B)) / np.prod(size)
    # 4 pi / K^2 (full + short (1 - exp(-K^2 / 4 omega^2))) over all space
    whole = lambda x: 16 * np.pi**2 * np.sqrt(np.pi / x) / 2  # noqa: E731
    want = (full + short) * whole(a) - short * whole(a + 1 / (4 * omega**2))
    assert total == pytest.approx(want, rel=0.02)
    plain = Coulomb(B, size, Coulomb.shares(full, short, omega), average=False)
    assert np.isfinite(plain(K)).all() and plain(np.zeros((1, 3)))[0] == pytest.approx(
        short * np.pi / omega**2
    )
    far = np.array([[3.0, 1.0, 2.0]])
    assert v(far) == pytest.approx(plain(far), rel=0.02)
    # the two parts of a split add up, and slopes are slopes
    some, h = np.random.default_rng(3).normal(size=(6, 3)) * 0.4, 1e-4
    smooth, long = v.split(0.15)
    assert np.allclose(smooth(some) + (long(some) if long else 0), v(some), rtol=1e-6)
    for f in (v, plain, smooth):
        ends = [(f.slopes(some + h * d)[0] - f.slopes(some - h * d)[0]) / (2 * h) for d in np.eye(3)]
        assert np.allclose(
            f.slopes(some)[1], np.transpose(ends), rtol=2e-3, atol=1e-3 * abs(np.array(ends)).max()
        )


def test_a_spinor_turns_with_the_crystal():
    x, y, z = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])
    rng = np.random.default_rng(1)
    for sign in (1, -1):  # an inversion does nothing to the spin
        Q = np.linalg.qr(rng.normal(size=(3, 3)))[0]
        R = Q * np.linalg.det(Q)
        U = spin_turn(sign * R)
        assert np.allclose(U @ U.conj().T, np.eye(2)) and np.linalg.det(U) == pytest.approx(1)
        for i, s in enumerate((x, y, z)):  # U s_i U^+ = sum_j s_j R_ji
            assert np.allclose(U @ s @ U.conj().T, sum(a * b for a, b in zip((x, y, z), R[:, i])))


# ---------------------------------------------------------------- symmetry, and the vectors that stand for the operator
@pytest.mark.parametrize('spinor', [False, True])
def test_symmetry_gives_the_states_of_the_other_momenta(coupled, spinor):
    """The exchange out of the states that symmetry has left equals the one out of states solved at every momentum."""
    size, share = (2, 2, 2), (0.1, 0.3, 0.2)
    c = diamond(coupled, spinor=spinor)
    r = ground_state(c, size, tol=1e-9)
    few = Exchange(c, size, share)
    few.take(r['points'], r['states'], r['occupations'])
    free = Crystal(c.cell, c.places, c.kinds, c.cutoff, symmetry=False, spinor=spinor)
    points = [Momentum(free, k) for k in free.kpoints(size)[0]]
    states = []
    for p in points:
        p.set(r['V'])
        states.append(lowest(p, r['states'][0].shape[1], tol=1e-7)[1][:, : r['states'][0].shape[1]])
    every = Exchange(free, size, share)
    every.take(points, states, np.full((len(points), states[0].shape[1]), float(c.holds)))
    assert len(r['k']) < len(points) == len(every.q) == len(few.q)
    for p, x in zip(r['points'], r['states']):
        a, b = (X.vectors(p, x)[1] for X in (few, every))
        assert np.allclose(a, b, rtol=0, atol=0.03 * MEV) and a.max() < 0


def test_the_vectors_stand_for_the_operator(silicon):
    c = diamond(silicon)
    r = ground_state(c, (2, 2, 2), tol=1e-8, bands=6)
    X = Exchange(c, (2, 2, 2), PBE0.share)
    X.take(r['points'], r['states'], r['occupations'])
    p, x = r['points'][1], r['states'][1]
    W, e = X.vectors(p, x)
    y = X(p.k, p.m, x)
    assert np.allclose(-W @ (W.conj().T @ x), y, atol=1e-5 * np.abs(y).max())
    assert np.allclose((x.conj() * y).sum(axis=0), e, atol=1e-6)


def test_a_grid_without_zero_momentum_is_refused(silicon):
    with pytest.raises(ValueError, match='zero momentum'):
        exchange.whole_grid(diamond(silicon), (2, 2, 2), [np.array([0.25, 0.25, 0.25])])


# ---------------------------------------------------------------- all momenta, and derivatives of the energy
@pytest.mark.parametrize(
    'name, spinor',
    [
        pytest.param('HYB_GGA_XC_HSE06', False, marks=libxc),
        pytest.param('HYB_GGA_XC_HSE06', True, marks=libxc),
        ('PBE0', False),
        ('EXX', True),
    ],
)
def test_bands_at_momenta_that_were_not_in_the_grid(silicon, coupled, name, spinor):
    c = diamond(coupled if spinor else silicon, spinor=spinor)
    with ThreadPoolExecutor(2) as pool:
        r = ground_state_with_exchange(c, (2, 2, 2), F.functional(name), tol=1e-8, each=pool.map)
        n = r['states'][0].shape[1] * 5 // 4
        b = Reduced(
            c, r['V'], n, seeds=r['exchange'].inside(Wedge(c), r['points'], r['states']), each=pool.map
        )
        b.exchange(r['exchange'])
        near = 4 if name == 'EXX' else 1  # meV: four times the exchange, four times the error
        assert b.fock_miss < 0.5 * near * MEV
        for k in b.wedge(np.array([[0.13, 0.31, 0.02], [0.5, 0.5, 0]])):
            p = Momentum(c, k)
            p.set(r['V'])
            true = states_at(r['exchange'], p, n, lowest(p, n, tol=1e-5)[1], 1e-7)[0]
            assert np.allclose(b.solve(k[None])[0], true, rtol=0, atol=1.6 * near * MEV)
        # and their slopes
        k, h = np.array([0.13, 0.31, 0.02]), 1e-4
        k = b.wedge(k)[0]
        v = b.solve(k[None], slopes=True, common=True, fold=False)[1][0, 0]
        way = np.linalg.inv(c.reciprocal)
        ends = [b.solve((k + s * h * way)[:3], common=True, fold=False)[:, 0] for s in (1, -1)]
        assert np.allclose((ends[0] - ends[1]) / (2 * h), v, atol=2e-5)


def test_forces_and_stress_are_slopes_of_the_energy(silicon):
    def run(x):
        return ground_state_with_exchange(x, (1, 1, 1), PBE0, tol=1e-10)

    at = [[0.01, 0, 0], [0.26, 0.23, 0.27]]
    c = Crystal(5.1 * CUBIC, at, [silicon] * 2, 8.0)
    r, h = run(c), 0.003
    slope = [
        run(Crystal(c.cell, np.array(at) + [[s * h, 0, 0], [0, 0, 0]], c.kinds, 8.0))['energy']
        for s in (1, -1)
    ]
    slope = (slope[0] - slope[1]) / (2 * h)
    assert -(forces(c, r) @ c.cell.T)[0, 0] == pytest.approx(slope, abs=2e-5)

    weights = r['weights'][:, None] * r['occupations']
    S = stress(c, r, [r['exchange'].held(r['points'], r['states'], weights)])
    without = stress(c, r)
    assert np.abs(S - without).max() * UNIT > 1  # it matters
    # with the plane waves of the first cell in every cell, as the stress has it
    e = 1e-3 * np.diag([1.0, -0.5, 0.2])

    class Same(Momentum):
        def __init__(self, crystal, k, m=None):
            super().__init__(crystal, k, r['waves'][0])

    from unittest import mock

    with mock.patch('studio.planewave.scf.Momentum', Same):
        ends = [run(strained(c, s * e))['energy'] for s in (1, -1)]
    assert (S * e).sum() * UNIT == pytest.approx((ends[0] - ends[1]) / 2 / c.volume * UNIT, abs=2e-5)


# ---------------------------------------------------------------- a whole run
def test_a_finished_run_is_a_good_start(silicon):
    """The states of a similar crystal are taken over with their exchange. Few steps are left, and none is wasted."""
    c, steps = diamond(silicon), []
    first = ground_state_with_exchange(c, (2, 2, 2), PBE0, tol=1e-8, log=lambda *a: steps.append(a))
    long, before = len(steps), {name: first[name] for name in START}
    again = ground_state_with_exchange(
        diamond(silicon, scale=1.002),
        (2, 2, 2),
        PBE0,
        tol=1e-8,
        before=before,
        log=lambda *a: steps.append(a),
    )
    assert again['converged'] and len(steps) - long < 0.7 * long
    fresh = ground_state_with_exchange(diamond(silicon, scale=1.002), (2, 2, 2), PBE0, tol=1e-8)
    assert again['energy'] == pytest.approx(fresh['energy'], abs=0.01 * MEV)


@pytest.fixture
def crystal(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    def make(**more):
        cell = 5.43 / 2 * CUBIC
        atoms = [('Si', 0, 0, 0), ('Si', 0.25, 0.25, 0.25)]
        q = {'functional': 'PBE0', 'cutoff': 200, 'kpts': (2, 2, 2), 'accuracy': 1e-6, 'cores': 3, **more}
        return Calculation(cell, atoms, {'Si': pseudo_files.SOURCE}, **q)

    return make


def test_bands_and_gap(crystal):
    """More workers than momenta to share: a worker that waited for others would hang."""
    path = [[0, 0, 0], [0.25, 0.25, 0], [0.5, 0.5, 0]]
    gaps = {}
    for name in ('PBE', 'PBE0'):
        run = crystal(functional=name)
        run.bands(path, empty=4, spacing=0.2, masses=False)
        q = run.results
        gaps[name] = q['edges']['cbm'] - q['edges']['vbm']
        assert not q['metal'] and q['basis']['error_meV'] < 1
        assert np.array(q['path'])[0, 1:4] == pytest.approx(q['path'][0][1], abs=2e-3)  # three equal states
    assert 0.8 < gaps['PBE0'] - gaps['PBE'] < 2.0


def test_bands_of_a_strained_crystal(crystal):
    path = [[0, 0, 0], [0.25, 0.25, 0], [0.5, 0.5, 0]]
    run = crystal(cutoff=300)
    run.film(np.diag([-0.5, -0.5, 1]), 0.02, path, empty=4, nodes=3, frames=5)
    f = run.results['film']
    assert f['test']['error_meV'] < 5
    assert len(f['bands'][0]) == len(path)


def test_a_cell_at_rest(crystal):
    """The stress vanishes where the energy is lowest."""
    run = crystal(accuracy=1e-7, cutoff=400)
    c = run.crystal()
    S = run.stress(c, run.solve(c))[0][0, 0]
    E = [run.solve(run.crystal(run.cell * s))['energy'] * HARTREE for s in (0.995, 1.005)]
    slope = (E[1] - E[0]) / (abs(np.linalg.det(run.cell)) * (1.005**3 - 0.995**3))
    assert pytest.approx(slope * GPA, abs=0.1) == S * GPA
