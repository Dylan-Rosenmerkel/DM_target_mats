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
