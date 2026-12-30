"""The rules of engines/thin.py for GPAW: points with hardly any electrons, and points that no density can have."""

import numpy as np
import pytest
from ase.build import bulk, molecule
from test_inputs import request

from studio import advisor, workflow

libxc = pytest.importorskip('gpaw.xc.libxc')

NAMES = {
    'TPSS': 'MGGA_X_TPSS+MGGA_C_TPSS',
    'M06-L': 'MGGA_X_M06_L+MGGA_C_M06_L',
    'r2SCAN': 'MGGA_X_R2SCAN+MGGA_C_R2SCAN',
}


@pytest.fixture
def steady(monkeypatch):
    from studio.engines import thin

    monkeypatch.setattr(libxc.LibXC, 'calculate', libxc.LibXC.calculate)  # put back after the test
    return thin.steady


def values(kernel, n, sigma, tau, potential=0.0):
    """(energy density, potential, derivative to sigma, derivative to tau) at these points."""
    e, v = np.zeros(n.shape[1]), np.full(n.shape, potential)
    ds, dt = np.zeros(sigma.shape), np.zeros(tau.shape)
    kernel.calculate(e, n.copy(), v, sigma.copy(), ds, tau.copy(), dt)
    return e, v, ds, dt


def points(spins, share):
    """Points of an ordinary density with `share` of the smallest kinetic energy density they could have."""
    rng = np.random.default_rng(1)
    n = rng.uniform(0.01, 0.3, (spins, 40))
    slope = rng.normal(size=(spins, 3, 40)) * 0.2 * n[:, None]
    sigma = np.array([(slope[a] * slope[b]).sum(axis=0) for a in range(spins) for b in range(a, spins)])
    return n, sigma, share * sigma[::2] / (8 * n)


@pytest.mark.parametrize('spins', [1, 2])
@pytest.mark.parametrize('name', ['TPSS', 'M06-L'])
def test_the_potential_fits_the_energy_below_the_bound(steady, name, spins):
    steady(name)
    kernel = libxc.LibXC(NAMES[name])
    n, sigma, tau = points(spins, 0.6)
    e, v, ds, dt = values(kernel, n, sigma, tau)
    assert (dt == 0).all()
    step = 1e-5
    for s in range(spins):
        for x, found in ((n[s], v[s]), (sigma[::2][s], ds[::2][s])):
            keep, h = x.copy(), step * x
            x[:] = keep + h
            up = values(kernel, n, sigma, tau)[0]
            x[:] = keep - h
            down = values(kernel, n, sigma, tau)[0]
            x[:] = keep
            assert np.allclose((up - down) / (2 * h), found, rtol=1e-3, atol=1e-6)


@pytest.mark.parametrize('name', list(NAMES))
def test_possible_points_stay_as_they_were(steady, name):
    kernel = libxc.LibXC(NAMES[name])
    n, sigma, tau = points(1, 1.7)
    before = values(kernel, n, sigma, tau, potential=0.5)
    steady(name)
    after = values(kernel, n, sigma, tau, potential=0.5)
    assert all(np.array_equal(a, b) for a, b in zip(before, after))


def test_empty_space_counts_for_nothing(steady):
    steady('r2SCAN')
    n = np.array([[1e-3, 5e-7, 1e-9, -1e-8]])
    e, v, ds, dt = values(libxc.LibXC(NAMES['r2SCAN']), n, n**2, 0.3 * abs(n) ** (5 / 3), potential=0.5)
    assert e[0] < 0 and (e[1:] == 0).all()
    assert (v[0, 1:] == 0.5).all() and (ds[0, 1:] == 0).all() and (dt[0, 1:] == 0).all()


def gga(kernel, n, sigma):
    e, v, ds = np.zeros(n.shape[1]), np.zeros(n.shape), np.zeros(sigma.shape)
    kernel.calculate(e, n.copy(), v, sigma.copy(), ds)
    return e, v, ds


GROWING = [
    'GGA_X_B88',
    'GGA_X_RPW86',
    'GGA_X_LV_RPW86',
    'GGA_X_B86_R',
    'GGA_X_OPTB88_VDW',
    'GGA_X_OPTB86B_VDW',
]
LIMITED = ['GGA_X_PBE', 'GGA_X_PBE_R', 'GGA_X_RPBE', 'GGA_X_PBE_SOL', 'GGA_X_WC']


@pytest.mark.parametrize('spins', [1, 2])
@pytest.mark.parametrize('name', GROWING + LIMITED)
def test_a_slope_counts_only_where_electrons_are(steady, name, spins):
    """Thin points become those of a flat density for exchange without a limit. Every other point keeps its numbers."""
    kernel = libxc.LibXC(name)
    kernel.initialize(spins)
    total = np.array([1e-2, 1.1e-6, 0.9e-6, 1e-8])
    n = np.tile(total / spins, (spins, 1))
    sigma = np.tile((1.5 * total / spins) ** 2, (2 * spins - 1, 1))
    plain, flat = gga(kernel, n, sigma), gga(kernel, n, 0 * sigma)
    steady(name)
    e, v, ds = gga(kernel, n, sigma)
    first, last = np.s_[..., :2], np.s_[..., 2:]
    assert all(np.array_equal(a[first], b[first]) for a, b in zip((e, v, ds), plain))
    expected = flat if name in GROWING else plain
    assert np.allclose(e[last], expected[0][last], rtol=1e-12) and np.allclose(
        v[last], expected[1][last], rtol=1e-12
    )
    assert (ds[last] == (0 if name in GROWING else plain[2][last])).all()


def test_a_spin_direction_without_electrons_is_flat(steady):
    kernel = libxc.LibXC('GGA_X_B88')
    kernel.initialize(2)
    steady('BLYP')
    n = np.array([[1e-2], [1e-9]])
    sigma = np.array([[1e-4], [1e-11], [1e-18]])
    e, _, ds = gga(kernel, n, sigma)
    assert ds[0, 0] < 0 and ds[1, 0] == ds[2, 0] == 0
    assert e[0] == pytest.approx(gga(kernel, n * [[1], [0]], sigma * [[1], [0], [0]])[0][0], rel=1e-6)


def test_which_jobs_get_the_rules():
    silicon, water = bulk('Si', a=5.431), molecule('H2O', vacuum=4.0)
    water.pbc = True
    loose = "'eigenstates': 1e-06"
    for at, functional, rules, limit in (
        (silicon, 'r2SCAN', True, False),
        (water, 'TPSS', True, True),
        (water, 'vdW-DF-cx', True, False),
        (water, 'BLYP', True, False),
        (water, 'PBE', False, False),
        (water, 'PBEsol', False, False),
        (silicon, 'HSE06', False, False),
        (silicon, 'TB09', False, False),
    ):
        job = request(at, 'scf', 'gpaw', functional=functional)
        built = workflow.prepare(job)[1]['files']
        assert ('steady(XC)' in built['calc.py']) == ('thin.py' in built) == rules
        assert (loose in built['calc.py']) == limit


def test_a_functional_without_a_bottom_is_refused():
    """CH3 with M06-L reaches -91311 eV in its fourth step. Closed shells and crystals settle."""

    def refused(at, engine='gpaw', **params):
        p = request(at, 'scf', engine, functional='M06-L', **params)['params']
        return [x['text'] for x in advisor.validate(at, p, 'scf') if x['level'] == 'error']

    radical = molecule('CH3', vacuum=4.0)
    radical.pbc = True
    assert any('r²SCAN' in x for x in refused(radical, spin=True))
    assert not refused(radical, spin=False)
    assert not refused(bulk('Si', a=5.431), spin=True)
    assert any('r²SCAN' in x for x in refused(radical, 'builtin'))
    assert not refused(bulk('Si', a=5.431), 'builtin')
