"""Event rates: the Rate Lab against the project's own code, and against limits known by hand."""

import math

import numpy as np
import pytest
from ase.build import bulk

from dmtargets import constants as C
from studio import dm
from studio import structures as S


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
    pytest.importorskip('matplotlib')  # the script of the study makes a figure too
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


def lindhard(q, w, wp):
    """Loss function of an electron gas for energies far below q times the Fermi velocity, in closed form (hartree atomic units)."""
    kF = (3 * math.pi / 4 * wp**2) ** (1 / 3)
    z = q / (2 * kF)
    static = 1 + 4 * kF / (math.pi * q**2) * (0.5 + (1 - z * z) / (4 * z) * math.log(abs((z + 1) / (z - 1))))
    pairs = 2 * w / q**3
    return pairs / (static**2 + pairs**2)


@pytest.mark.parametrize('q', [0.002, 0.02, 0.3, 1.0])
def test_an_electron_gas_takes_up_little_energy_as_theory_says(q):
    """Dark matter is slower than the electrons of a metal, so this is the part that counts for light masses."""
    w, wp = 0.05 * q, 15.8 / 27.211386
    assert dm._mermin(q, np.array([w]), np.array([wp]))[0] == pytest.approx(lindhard(q, w, wp), rel=0.03)


def test_rates_of_a_metal():
    al = bulk('Al', 'fcc', a=4.05)
    metal = {'structure': S.to_dict(al), 'gap': 0.0, 'name': 'aluminium'}
    for model in ('dark_photon', 'millicharge', 'inelastic'):
        x = dm.run({'model': model, 'source': metal, 'mass': 1e5})
        assert np.isfinite(x['rate']).all() and min(x['rate']) > 0, model
        assert np.isfinite(x['spectrum']['dR']).all() and 'pairs' not in x
    x = dm.run({'model': 'absorb_vector', 'source': metal})
    assert np.isfinite(x['rate']).all() and 'metal' in x['warning']
    r = dm.load(metal)
    q = 0.5 * 0.529177  # 0.5 per Angstrom in atomic units
    there = float(np.ravel(r['W'](0.5 * dm.HBARC_A, 0.05))[0])
    assert 0.8 < there / lindhard(q, 0.05 / 27.211386, r_plasma(al)) < 1.6


def r_plasma(at):
    """Plasma energy of the outer electrons (hartree)."""
    return math.sqrt(4 * math.pi * dm.valence(at) / (at.get_volume() / 0.529177**3))


# ---------------------------------------------------------------- what counts as an event
SILICON = {'model': 'dark_photon', 'source': 'job:example-Si-optics', 'mass': 1e7}


def test_the_headline_counts_from_the_chosen_energy():
    all_, some = dm.run(SILICON), dm.run({**SILICON, 'emin': 10})
    w, d = (np.array(all_['spectrum'][k]) for k in ('w', 'dR'))
    above = np.interp(np.linspace(10, w[-1], 4000), w, d)
    assert some['rate_at_mass'] == pytest.approx(np.trapezoid(above, np.linspace(10, w[-1], 4000)), rel=0.01)
    assert all_['rate_at_mass'] == pytest.approx(np.trapezoid(d, w), rel=0.01)
    assert sum(p['rate'] for p in some['pairs']) < 1.02 * some['rate_at_mass'] < all_['rate_at_mass']
    assert some['m_min'] == pytest.approx(2 * 10 / (C.vE + C.vesc) ** 2)
    light = dm.run({'model': 'absorb_vector', 'source': SILICON['source'], 'emin': 5})
    assert min(light['masses']) == pytest.approx(5)  # an absorbed particle gives up its whole mass
    with pytest.raises(ValueError, match='ends at'):
        dm.run({'model': 'absorb_vector', 'source': SILICON['source'], 'emin': 1e4})


def test_an_indirect_gap_sets_the_lightest_mass_and_the_pairs():
    """The response to light starts at the smallest direct gap; a particle that brings momentum needs the indirect one only."""
    r, x = dm.load(SILICON['source']), dm.run(SILICON)
    assert r['gap'] > r['edge'] + 1
    assert x['m_min'] == pytest.approx(2 * r['edge'] / (C.vE + C.vesc) ** 2)
    w, d = (np.array(x['spectrum'][k]) for k in ('w', 'dR'))
    one = w < 4 * r['edge']  # the second pair costs three gaps more
    assert x['pairs'][0]['rate'] == pytest.approx(float((d * np.gradient(w))[one].sum()))
    assert (
        dm.rate(r, 1.05 * x['m_min'], dm.form('dark_photon', {})) == 0
    )  # what the page then says, in rates.js


def test_a_large_energy_loss_needs_a_heavy_particle():
    x = dm.run({**SILICON, 'model': 'inelastic', 'params': {'delta': 1e5}, 'mass': 1e11})
    assert x['masses'][0] < x['masses'][-1] and x['m_min'] > 1e9
