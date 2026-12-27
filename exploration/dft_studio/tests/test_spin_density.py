"""Magnets with Studio's plane-wave program: functionals of two densities, one for each direction of the spin, and the ground state that they lead to."""

import numpy as np
import pytest

from studio.planewave import functionals as F
from studio.planewave import library

pytestmark = pytest.mark.skipif(not library.path('xc'), reason='needs libxc')
KINDS = [
    'LDA',
    'PBE',
    'GGA_X_B88+GGA_C_LYP',
    'MGGA_X_TPSS+MGGA_C_TPSS',
    'MGGA_X_R2SCAN+MGGA_C_R2SCAN',
    'HYB_GGA_XC_HSE06',
]


def points(seed=0, count=400):
    """Densities [spin], slopes [spin, direction] and kinetic energies [spin] as electrons can have them, from next to nothing to the inside of an atom."""
    draw = np.random.default_rng(seed)
    n = 10 ** draw.uniform(-7.5, 0.5, (1, count)) * draw.uniform(0.05, 1, (2, count))
    slope = n[:, None] ** (4 / 3) * draw.normal(0, 2, (2, 3, count))
    tau = (slope**2).sum(axis=1) / (8 * n) + draw.uniform(0, 2, (2, count)) * n ** (5 / 3)
    return n, slope, tau


def products(slope):
    a, b = slope
    return np.array([(a * a).sum(axis=0), (a * b).sum(axis=0), (b * b).sum(axis=0)])


@pytest.mark.parametrize('name', KINDS)
def test_without_spin_it_is_the_usual_functional(name):
    n, slope, tau = points()
    use = (
        n[0] > 1e-7
    )  # below that the correlation of libxc differs between the two by up to 1e-4 Ha for each electron
    n, slope, tau = n[0][use], slope[0][:, use], tau[0][use]
    e, by_n, by_s, by_t = F.functional(F.ELSEWHERE.get(name, name))(n, (slope**2).sum(axis=0), tau)
    E, by_N, by_S, by_T = F.functional(name, True)(
        np.array([n, n]) / 2, products(np.array([slope, slope]) / 2), np.array([tau, tau]) / 2
    )
    assert np.allclose(E, e, rtol=1e-9, atol=1e-16)
    assert np.allclose(by_N, by_n, rtol=1e-6, atol=1e-9)
    flow, whole = (2 * by_S[0] + by_S[1]) / 2, 2 * by_s  # both times the slope of the whole density
    assert np.allclose(flow * np.abs(slope), whole * np.abs(slope), rtol=1e-5, atol=1e-9)
    assert by_t is None or np.allclose(by_T, by_t, rtol=1e-6, atol=1e-9)


@pytest.mark.parametrize('name', KINDS)
def test_derivatives(name):
    """What the energy gains from a small change of the densities, slopes and kinetic energies, everywhere, also where next to nothing is left."""
    f, (n, slope, tau) = F.functional(name, True), points(1)
    draw, h = np.random.default_rng(2), 1e-4
    dn, ds, dt = (h * x * draw.uniform(-1, 1, x.shape) for x in (n, slope, tau))

    def energy(side):
        return f(n + side * dn, products(slope + side * ds), tau + side * dt)[0]

    _, by_n, by_s, by_t = f(n, products(slope), tau)
    along = np.array([(slope[i] * ds[j]).sum(axis=0) for i, j in ((0, 0), (0, 1), (1, 0), (1, 1))])
    want = (by_n * dn).sum(axis=0) + 2 * by_s[0] * along[0] + by_s[1] * (along[1] + along[2])
    want += 2 * by_s[2] * along[3] + (0 if by_t is None else (by_t * dt).sum(axis=0))
    found = (energy(1) - energy(-1)) / 2
    size = np.abs(by_n * dn).sum(axis=0) + np.abs(f(n, products(slope), tau)[0]) * h
    assert np.median(np.abs(found - want) / size) < 1e-6
    assert (np.abs(found - want) / size).max() < 2e-3


@pytest.mark.parametrize('name', KINDS[1:])
def test_slopes_do_not_count_where_nothing_is_left(name):
    """Not one by one and not their product, which gave TPSS wells of 40 Ha for electrons with the spin that a hydrogen atom has none of."""
    n, empty = np.logspace(-9.5, -6.7, 40), np.zeros(40)
    for steep in (
        4,
        1e-3,
    ):  # the squares of the smaller ones are below the smallest number that the functionals are asked for
        slope = np.array([[steep * n, empty, empty], [empty] * 3])
        _, _, by_s, _ = F.functional(name, True)(
            np.array([n, empty]), products(slope), np.array([2 * n, empty])
        )
        assert not by_s.any()


@pytest.mark.parametrize('name', KINDS)
def test_thin_densities_give_small_potentials(name):
    """Two hundred thousand points with next to no electrons, among them those where TPSS of libxc fails."""
    draw, count = np.random.default_rng(1), 200000
    n = 10 ** draw.uniform(-10, -7, count) * np.array([np.ones(count), 10 ** draw.uniform(-3, 0, count)])
    slope = n[:, None] * draw.normal(0, 2, (2, 3, count))
    e, by_n, _, by_t = F.functional(name, True)(n, products(slope), 2 * n)
    assert np.abs(e / n.sum(axis=0)).max() < 0.02
    assert np.abs(by_n).max() < 0.05


distant = pytest.mark.skipif(library.path('vdwxc') is None, reason='needs libvdwxc')
CELL = 6 * np.eye(3)


def grid(low, high, seed=3):
    """Densities [spin, grid] and the squares of their slopes. The second direction of the spin holds between 10^low and 10^high electrons per bohr^3."""
    draw, shape = np.random.default_rng(seed), (8, 8, 8)
    n = np.array([10 ** draw.uniform(-2.5, -1, shape), 10 ** draw.uniform(low, high, shape)])
    k = np.cbrt(6 * np.pi**2 * n)
    return n, (2 * k * n * 10 ** draw.uniform(-1, 2.5, n.shape)) ** 2


@distant
@pytest.mark.parametrize('name', library.Distant.KINDS)
def test_distant_electrons_without_spin(name):
    n, sigma = grid(-2.5, -1)
    f, half = library.Distant(name), np.array([n[0], n[0]]) / 2
    e, by_n, by_s = f(n[0], sigma[0], CELL)
    E, by_N, by_S = f(half, np.array([sigma[0], sigma[0]]) / 4, CELL)
    assert pytest.approx(e, rel=1e-6) == E
    assert np.allclose(by_N, by_n, rtol=1e-4, atol=1e-7)
    assert np.allclose(by_S * sigma[0] / 2, by_s * sigma[0], rtol=1e-4, atol=1e-7)


@distant
@pytest.mark.parametrize('name', library.Distant.KINDS)
@pytest.mark.parametrize('low, high', [(-3, 0), (-5, -3), (-7, -4), (-9, -6)])
def test_derivatives_of_distant_electrons(name, low, high):
    f, (n, sigma) = library.Distant(name), grid(low, high)
    _, by_n, by_s = f(n, sigma, CELL)
    volume, h = np.linalg.det(CELL) / n[0].size, 1e-4
    for seed in range(4):
        draw = np.random.default_rng(seed)
        dn, ds = (h * x * draw.uniform(-1, 1, x.shape) for x in (n, sigma))
        found = (f(n + dn, sigma + ds, CELL)[0] - f(n - dn, sigma - ds, CELL)[0]) / 2 / volume
        assert found == pytest.approx((by_n * dn + by_s * ds).sum(), rel=1e-4, abs=1e-12)


@distant
@pytest.mark.parametrize('name', library.Distant.KINDS)
def test_a_direction_without_electrons_changes_nothing(name):
    """libvdwxc alone lets a millionth of the electrons double this energy when their density is steep, and gives them wells of any depth."""
    f, (n, sigma) = library.Distant(name), grid(-9, -8)
    alone = f(np.array([n[0], 1e-14 + 0 * n[0]]), sigma * [[[[1]]], [[[0]]]], CELL)[0]
    for steep in (1, 1e3, 1e6):
        e, by_n, _ = f(n, sigma * [[[[1]]], [[[steep]]]], CELL)
        assert e == pytest.approx(alone, rel=1e-5)
        assert np.abs(by_n).max() < 0.1
