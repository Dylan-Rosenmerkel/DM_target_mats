"""Exact exchange in our own plane-wave engine, for hybrid functionals. The reference numbers were computed with Quantum ESPRESSO 7.6 and the same file,
cutoff and momenta, with a plain sum over them."""

import itertools
import json
import os

import numpy as np
import pseudo_files
import pytest
from ase import Atoms

from studio import tools
from studio.planewave import exchange, library
from studio.planewave import functionals as F
from studio.planewave.calculation import GPA, Calculation
from studio.planewave.crystal import HARTREE, Crystal
from studio.planewave.exchange import Coulomb, Exchange, ground_state_with_exchange, pole, states_at
from studio.planewave.forces import forces
from studio.planewave.products import Grid, Products, overlap
from studio.planewave.pseudo import Pseudo, spin_turn
from studio.planewave.reduced import Reduced, Wedge
from studio.planewave.scf import START, Momentum, ground_state, lowest
from studio.planewave.stress import strained, stress
from studio.planewave.team import Team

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
    r = ground_state_with_exchange(c, (2, 2, 2), PBE0, tol=3e-10, average=False, each=Team(2))
    assert r['converged'] and len(r['k']) == want['points']
    assert r['energy'] == pytest.approx(want['energy'], abs=0.02 * MEV)
    assert np.allclose(np.sort(r['bands'].ravel())[::3], want['bands'], rtol=0, atol=0.1 * MEV)
    assert np.allclose(forces(c, r), want['forces'], rtol=0, atol=2e-5)


# ---------------------------------------------------------------- functionals with a share of it
def test_a_quarter_of_exact_exchange():
    rho, sigma = np.array([1e-3, 0.02, 0.4]), np.array([1e-7, 1e-4, 0.3])
    whole, mixed = F.functional('PBE'), PBE0
    assert whole.share is None and mixed.share == (0.25, 0, 0)
    s2 = sigma / (2 * (3 * np.pi**2 * rho) ** (1 / 3) * rho) ** 2
    exchange_ = -0.75 * (3 / np.pi) ** (1 / 3) * rho ** (4 / 3) * F.enhancement('pbe')(s2)[0]
    assert np.allclose(whole(rho, sigma)[0] - mixed(rho, sigma)[0], 0.25 * exchange_, rtol=1e-12)
    assert not np.any(F.functional('EXX')(rho, sigma)[:3]) and F.functional('EXX').share == (1, 0, 0)


@libxc
def test_hybrids_of_the_library():
    rho, sigma = np.array([1e-3, 0.02, 0.4]), np.array([1e-7, 1e-4, 0.3])
    assert np.allclose(F.functional('HYB_GGA_XC_PBEH')(rho, sigma)[0], PBE0(rho, sigma)[0], atol=2e-6)
    assert F.functional('HYB_GGA_XC_HSE06').share == (0, 0.25, 0.11)
    assert F.functional('HYB_GGA_XC_HSE06(_beta=0.4)').share == (0, 0.4, 0.11)
    # Without any, PBE is left, but in the form of the exchange hole
    none = F.functional('HYB_GGA_XC_HSE06(_beta=0)')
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


@pytest.mark.parametrize('width, spread', [(0.1, 0.01), (0.1, 0.002)])
def test_the_average_of_the_pole(width, spread):
    """Against the integral over the angles, which leaves one over the distance r: the average of 1/r^2 with a Gauss function around k. The derivative by
    its variance s gives the average with less spread."""
    r = np.linspace(1e-6, 3, 200001)

    def direct(k, s):
        way = np.exp(-((r - k) ** 2) / (2 * s)) - np.exp(-((r + k) ** 2) / (2 * s))
        return np.trapezoid(way / r, r) / (k * np.sqrt(2 * np.pi * s))

    s, h = width**2, 1e-5
    for k in (0.02, 0.05, 0.15, 0.4, 1.0):  # on both sides of the place where the series ends
        want = direct(k, s) - (s - spread) * (direct(k, s + h) - direct(k, s - h)) / (2 * h)
        value, slope = pole(np.array([k**2, k**2 + 1e-6, k**2 - 1e-6]), width, spread)
        assert value[0] == pytest.approx(want, rel=1e-5)
        assert slope[0] == pytest.approx((value[1] - value[2]) / 2e-6, rel=1e-5)


@pytest.mark.parametrize('size', [(2, 2, 2), (3, 3, 2)])
def test_the_error_of_a_grid_has_no_ripples(size):
    """The sum of v(k - q) over the grid of the momenta q may depend on where k lies between them, but only smoothly. With small steps the bands get
    ripples: a few meV, which nobody sees, with slopes as large as those of the bands."""
    B = 2 * np.pi * np.linalg.inv(np.array([[7, 0, 0], [2, 6, 0], [1, 1, 6.5]])).T
    v = Coulomb(B, size, Coulomb.shares(0.25, 0, 0))
    q = np.stack(np.meshgrid(*[np.arange(-5 * s, 5 * s + 1) for s in size], indexing='ij'), -1) / size
    line, sums = np.linspace(0, 0.5, 51), []
    for step in line:
        K = (q.reshape(-1, 3) + step * np.array([1, 0.4, 0.3]) / size) @ B
        sums.append(v(K) @ np.exp(-0.7 * (K**2).sum(axis=1)))
    smooth = np.polynomial.Polynomial.fit(line, sums, 6)
    assert np.abs(sums - smooth(line)).max() < 1e-5 * np.mean(sums)


@pytest.mark.parametrize('size', [(2, 2, 2), (3, 3, 3), (4, 4, 2)])
def test_the_average_has_the_symmetry_of_the_grid(size):
    """Rotations of a cube, for those that also map the grid onto itself: the third size has fewer."""
    B = 2 * np.pi * np.linalg.inv(5 * CUBIC).T
    v = Coulomb(B, size, Coulomb.shares(0.25, 0.3, 0.2))
    K = np.array([0.3, -0.5, 0.8]) / np.sqrt(0.98)
    turns = [
        np.eye(3)[list(p)] * s
        for p in itertools.permutations(range(3))
        for s in itertools.product((1, -1), repeat=3)
    ]
    step = B / np.array(size)[:, None]
    turns = [R for R in turns if np.allclose((x := step @ R @ np.linalg.inv(step)), np.rint(x), atol=1e-9)]
    assert len(turns) == (48 if size[2] == size[0] else 8)
    for length in (0.2, 0.7, 1.5, 4.0):
        assert np.ptp(v(length * np.array([R @ K for R in turns]))) < 1e-12 * v(length * K[None])[0]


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


def check_all_at_once(c, size, r):
    """Every pair of momenta once, against the whole sum for each momentum."""
    X = Exchange(c, size, (0.25, 0.5, 0.2))
    X.take(r['points'], r['states'], r['occupations'])
    found = X.everywhere(r['points'], r['states'], r['occupations'])
    for p, x, (W, e) in zip(r['points'], r['states'], found):
        y = X(p.k, p.m, x)
        assert np.allclose(-W @ (W.conj().T @ x), y, rtol=0, atol=3e-6 * np.abs(y).max())
        assert np.allclose((x.conj() * y).sum(axis=0), e, rtol=0, atol=2e-3 * MEV)
    return X._pairs(r['points'], r['states'])


@pytest.mark.parametrize('spinor', [False, True])
def test_pairs_of_momenta_that_are_equal_are_done_once(coupled, spinor):
    c = diamond(coupled, spinor=spinor)
    r = ground_state(c, (3, 3, 3), tol=1e-11)
    own, pairs = check_all_at_once(c, (3, 3, 3), r)
    assert min(len(x) for x in own) > 1 and len(pairs) < 27 * len(r['k']) / 4
    if not spinor:  # the estimate of the time counts them without the engine
        at = Atoms('Si2', cell=c.cell, scaled_positions=c.places, pbc=True)
        assert len(pairs) == tools.ibz_pairs(at, (3, 3, 3))
    # what the pairs stand for is the whole sum of each momentum
    assert sum(here + there for *_, here, there in pairs) == 27 * len(r['k'])
    # not a crystal with an inversion centre at the origin, nor one with a rotation
    low = Crystal(c.cell, [[0.1, 0.2, 0.3], [0.33, 0.47, 0.52]], c.kinds, c.cutoff, spinor=spinor)
    r = ground_state(low, (2, 2, 1), tol=1e-11)
    check_all_at_once(low, (2, 2, 1), r)


def test_a_level_that_is_cut_in_two(silicon):
    """The lowest empty level of silicon at zero momentum has three states. With two of them symmetry cannot be used there."""
    c = diamond(silicon)
    for bands, symmetric in ((6, False), (7, True)):
        r = ground_state(c, (2, 2, 2), tol=1e-11, bands=bands)
        assert np.abs(r['occupations'][:, 4:]).max() == 0
        zero = next(i for i, k in enumerate(r['k']) if not k.any())
        own, _ = check_all_at_once(c, (2, 2, 2), r)
        assert len(own[zero]) == (2 * len(c.rotations) if symmetric else 1)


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


# ---------------------------------------------------------------- products of states from a few points
@pytest.mark.parametrize('parts, half', [(1, False), (2, False), (1, True)])
def test_a_grid_and_its_waves(parts, half):
    """Products and projections on the grid are sums over plane waves. half: functions with real coefficients, of which half of the points are enough."""
    rng, box = np.random.default_rng(5), np.array([4, 3, 5])
    m = np.array([x for x in itertools.product(range(-3, 4), repeat=3) if np.dot(x, x) < 10])
    mesh = Grid((13, 14, 15), box, parts, half)
    x, y = (
        rng.normal(size=(parts * len(m), 3)) + (0 if half else 1j * rng.normal(size=(parts * len(m), 3)))
        for _ in 'ab'
    )
    fx, fy = mesh.boxed(m, x), mesh.boxed(m, y)
    assert fx.shape[1:3] == (parts, 7 if half else 13)
    assert np.allclose(mesh.unboxed(fx, m), x, atol=2e-6)
    found = mesh.waves(overlap(fx, fy))
    numbers = np.stack(np.meshgrid(*[np.arange(-n, n + 1) for n in box], indexing='ij'), -1).reshape(-1, 3)
    where = {tuple(a): i for i, a in enumerate(m)}
    x, y = (z.reshape(parts, len(m), 3) for z in (x, y))
    for i in rng.integers(len(numbers), size=12):  # sum_m x^*(m) y(m + G)
        pairs = [(a, where[b]) for a, p in enumerate(m) if (b := tuple(p + numbers[i])) in where]
        want = sum((x[:, a].conj() * y[:, b]).sum(axis=0) for a, b in pairs)
        assert np.allclose(found[:, i], want, atol=1e-5)


def test_products_from_a_few_points(coupled):
    """Products of filled states with other functions are known from their values at some points, better the more there are."""
    c = diamond(coupled, spinor=True)
    r = ground_state(c, (2, 2, 2), tol=1e-7, bands=12)
    X = Exchange(c, (2, 2, 2), PBE0.share)
    X.take(r['points'], r['states'], r['occupations'])
    mesh = Grid(X.grid, X.box, 2, half=False)
    p, x = r['points'][1], r['states'][1]
    f, (_, w) = mesh.boxed(p.m, x), (X.q[3], mesh.boxed(*X.states[3]))
    want = np.array([mesh.waves(overlap(one, f)) for one in w])
    miss = []
    for goal in (1e-3, 1e-5, 1e-7):
        P = Products(mesh, f, X.states, goal=goal)
        a, b = (z.reshape(len(z), 2, -1)[..., P.points] for z in (w, f))
        mine = np.array([(one.conj() * b).sum(axis=1) @ P.z.T for one in a])
        miss.append((np.abs(mine - want) ** 2).sum() / (np.abs(want) ** 2).sum())
        assert P.left < goal and len(P.points) < 0.2 * np.prod(mesh.size)
    assert miss[0] < 1e-2 and miss[1] < 1e-4 and miss[2] < 1e-6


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
    each = Team(2)
    r = ground_state_with_exchange(c, (2, 2, 2), F.functional(name), tol=1e-8, each=each)
    n = r['states'][0].shape[1] * 5 // 4
    b = Reduced(c, r['V'], n, seeds=r['exchange'].inside(Wedge(c), r['points'], r['states']), each=each)
    b.exchange(r['exchange'], goal=1e-7)
    near = 4 if name == 'EXX' else 1  # meV: four times the exchange, four times the error
    images = r['exchange'].inside(b.wedge, r['points'], r['states'])
    for p, x, fock, image in zip(r['points'], r['states'], r['fock'], images):
        true = -(np.abs(fock.conj().T @ x) ** 2).sum(axis=0)
        assert np.allclose(b.exchange_of(b.wedge(p.k)[0], *image), true, rtol=0, atol=0.3 * near * MEV)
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
    # patches.py asks for the states below a set, and there may be none
    H, push = next(b.at(k[None] @ c.reciprocal, True))
    assert np.shape(push(np.zeros((len(H), 0)))) == (3, len(H), 0)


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
        def __init__(self, crystal, k, m=None, **more):
            super().__init__(crystal, k, r['waves'][0], **more)

    from unittest import mock

    with mock.patch('studio.planewave.scf.Momentum', Same):
        ends = [run(strained(c, s * e))['energy'] for s in (1, -1)]
    assert (S * e).sum() * UNIT == pytest.approx((ends[0] - ends[1]) / 2 / c.volume * UNIT, abs=2e-5)


HIGH = 10.26  # bohr
SIDE = HIGH / np.sqrt(2)
CELLS = {
    # two and three primitive cells of silicon, whose symmetries shift the crystal by quarters and sixths of the cell
    'quarters': (np.diag([SIDE, SIDE, HIGH]), [[0.5, 0.5, 0], [0, 0.5, 0.25], [0, 0, 0.5], [0.5, 0, 0.75]]),
    'sixths': (
        [[SIDE, 0, 0], [-SIDE / 2, SIDE * np.sqrt(3) / 2, 0], [0, 0, HIGH * np.sqrt(3)]],
        [np.array([2, 1, 1]) * i / 3 + [0, 0, z] for i in range(3) for z in (-0.125, 0.125)],
    ),
}


@pytest.mark.parametrize('name', CELLS)
def test_a_cell_of_several_primitive_ones(silicon, name):
    """The symmetries must not change anything. They once lost every wave that such a shift multiplies with i."""
    cell, places = CELLS[name]
    ends = []
    for symmetry in (True, False):
        c = Crystal(cell, places, [silicon] * len(places), 12.0, symmetry=symmetry)
        ends.append(ground_state_with_exchange(c, (2, 2, 1), PBE0, tol=1e-9, each=Team(2)))
        if symmetry:
            assert c.real_matrix and np.abs(2 * c.shifts - np.rint(2 * c.shifts)).max() > 0.1
    a, b = ends
    assert a['converged'] and b['converged']
    assert a['energy'] == pytest.approx(b['energy'], abs=0.01 * MEV)
    assert a['bands'][0] == pytest.approx(b['bands'][0], abs=0.1 * MEV)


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


def test_a_level_of_the_first_cycle_that_belongs_above_the_gap(crystal, monkeypatch):
    """In stretched silicon, as in germanium, a single level lies below the threefold one at the top at k = 0 without exact exchange. If the first four states
    stayed filled, the threefold level would be cut in two, and exact exchange would hold it like that."""
    wide = {'functional': 'EXX', 'cutoff': 200, 'accuracy': 1e-6, 'cores': 1}

    def run():
        q = crystal(**wide)
        q.cell = 6.2 / 2 * CUBIC
        c = q.crystal()
        r = q.solve(c)
        return q, r, r['exchange'].torn(r['points'][0], r['states'][0])

    q, r, torn = run()
    assert torn < 1e-6 and np.ptp(r['bands'][0][1:4]) * HARTREE < 1e-3
    assert q._gap(r) * HARTREE > 5
    # that is what this test would miss without the first step
    monkeypatch.setattr('studio.planewave.levels.whole', lambda X, r, search: r)
    with pytest.raises(ValueError, match='smearing'):
        run()


def test_the_gap_on_the_grid(crystal):
    """It is known without a look at every momentum, and earlier still if the question is only whether there is one."""
    run = crystal(functional='HYB_GGA_XC_HSE06', kpts=(4, 4, 4), cutoff=150)
    c = run.crystal()
    r = run.solve(c)
    filled, looked = r['states'][0].shape[1], []

    def empty(p):
        p.set(r['V'], r['W'])
        return states_at(r['exchange'], p, filled + 1, lowest(p, filled + 1)[1], 1e-5)[0][filled]

    levels = [empty(p) for p in r['points']]
    true = min(levels) - r['bands'].max()
    call = Exchange.__call__

    def counted(self, k, *more):
        looked.append(tuple(k))
        return call(self, k, *more)

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(Exchange, '__call__', counted)
        assert run._gap(r, 1e-4) == pytest.approx(true, abs=1e-4)
        assert len(set(looked)) < len(levels) / 2
        looked.clear()
        assert run._gap(r, 1e-4, 0.01) == pytest.approx(true, abs=1e-4)
        assert not looked  # known, as long as the atoms stay where they are
        run.rooms.seen.clear()
        assert true - 1e-4 < run._gap(r, 1e-4, 0.01) < 1
        assert len(set(looked)) == 1
        run.rooms.seen.clear()
        looked.clear()
        r['bands'] = r['bands'] + 0.5  # as if filled and empty bands overlapped
        assert run._gap(r, 1e-4, 0.01) < 0 and len(set(looked)) == 1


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
