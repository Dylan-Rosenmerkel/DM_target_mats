"""Event rates: the Rate Lab against the project's own code, and against limits known by hand."""

import math

import numpy as np
import pytest

from dmtargets import constants as C
from studio import dm


def package(name):
    ids = [p['id'] for p in dm.packages() if f'/{name}/' in p['id']]
    if not ids:
        pytest.skip('no response package in this checkout')
    return dm.load(ids[0])


@pytest.mark.parametrize('mediator', ['heavy', 'light'])
@pytest.mark.parametrize('mass', [3e6, 1e7, 1e8])
def test_against_project_rates(mediator, mass):
    from dmtargets.rates import scatter_rate_per_sigma

    r = package('Ge')
    F = dm.form('dark_photon' if mediator == 'heavy' else 'millicharge', {})
    mine = dm.rate(r, mass, F)
    ref = scatter_rate_per_sigma(
        lambda q, w: np.where(w >= r['gap'], r['W'](q, w), 0),
        mass,
        r['density'],
        mediator,
        E_th=r['gap'],
    )
    assert mine == pytest.approx(float(np.ravel(ref)[0]), rel=0.02)


def test_nothing_below_threshold():
    r = package('Ge')
    lightest = 2 * r['gap'] / (C.vE + C.vesc) ** 2
    assert dm.rate(r, 0.99 * lightest, dm.form('dark_photon', {})) == 0
    assert dm.rate(r, 1.5 * lightest, dm.form('dark_photon', {})) > 0


def test_mediator_mass_interpolates():
    q = np.array([10.0, 1e3, 1e5])
    heavy, light = dm.form('dark_photon', {'m_med': 1e12}), dm.form('dark_photon', {'m_med': 1e-6})
    assert np.allclose(heavy(q), 1, rtol=1e-6)
    assert np.allclose(light(q), (dm.Q0 / q) ** 2, rtol=1e-6)


def test_dark_photon_cross_section():
    p = {'eps': 1e-4, 'alpha_D': 0.5, 'm_med': 3e7}
    m = 1e7
    mu = m * C.m_e / (m + C.m_e)
    natural = 16 * math.pi * C.alpha * 0.5 * 1e-8 * mu**2 / ((C.alpha * C.m_e) ** 2 + 9e14) ** 2
    assert dm.sigma_e('dark_photon', p, m) == pytest.approx(natural * dm.HBARC_A**2 * 1e-16, rel=1e-4)


def test_rate_stays_below_the_sum_rule_limit():
    """Causality and electron number bound every rate (exploration/physics/sum_rule_bound.py)."""
    import importlib.util
    import pathlib

    path = pathlib.Path(__file__).resolve().parents[2] / 'physics' / 'sum_rule_bound.py'
    spec = importlib.util.spec_from_file_location('sum_rule_bound', path)
    B = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(B)
    r = package('Ge')
    wp = B.plasma_energy(14, 72.63 * 1.66053907 / r['density'])
    for m in (1e6, 1e7):
        for F in B.MEDIATORS.values():
            assert 0 < dm.rate(r, m, F) < B.bound(m, F, r['density'], wp, r['gap'])
