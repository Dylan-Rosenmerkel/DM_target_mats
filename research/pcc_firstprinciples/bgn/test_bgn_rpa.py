"""Limit tests of bgn_rpa.py (run: python -m pytest research/pcc_firstprinciples/bgn/test_bgn_rpa.py; ~1-2 min).

Each test checks one piece against an exact result it must reproduce:
- T -> 0 exchange energy of the electron gas, -e^2 kF^4/(4 pi^3);
- static and imaginary-frequency response vs the T = 0 Lindhard function;
- Boltzmann static response vs the closed form (Dawson);
- multiband hole response: q -> 0 static limit -1/kT (overlap factors conserve probability);
- classical plasma: electron correlation -e^2 ks/2, electron-donor -e^2 ks/4, hole ring -e^2 ks/2, hole-donor -e^2 ks/4;
- Beth-Uhlenbeck hole-donor term -> its second-order (linear-response) value as the potential is scaled to zero.
The RPA correlation energy of jellium (-0.0789 Ha at rs = 1 at T -> 0) is checked in the README (slow: needs T/T_F << 1).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bgn_rpa as B  # noqa: E402


def test_exchange_T0():
    v = B.Valley(150.0, 10.0)
    kF = (3 * np.pi ** 2 * v.n) ** (1 / 3)
    assert abs(v.fx() / (-B.E2 * kF ** 4 / (4 * np.pi ** 3)) - 1) < 2e-3


def test_lindhard():
    v = B.Valley(150.0, 10.0)
    kF = (3 * np.pi ** 2 * v.n) ** (1 / 3)
    q = np.array([0.01, 0.5, 1.5, 1.99, 2.01, 3.0]) * 2 * kF
    D = kF / (np.pi ** 2 * 2 * B.CE)
    x = q / (2 * kF)
    F = 0.5 + (1 - x ** 2) / (4 * x) * np.log(np.abs((1 + x) / (1 - x)))
    assert np.allclose(v.chi_static(q) / (-D * F), 1, atol=2e-3)
    nu = 0.3 * B.CE * kF ** 2
    u = nu / (2 * B.CE * q * kF)
    Fi = 0.5 + (1 - x ** 2 + u ** 2) / (8 * x) * np.log(((1 + x) ** 2 + u ** 2) / ((1 - x) ** 2 + u ** 2)) \
        - u / 2 * (np.arctan((1 + x) / u) + np.arctan((1 - x) / u))
    assert np.allclose(v._chi_nu(q, nu) / (-D * Fi), 1, atol=2e-3)


def test_boltzmann_static():
    T = 135.0
    vn = B.Valley(-12.0, T)
    q = np.array([1e-4, 0.01, 0.03, 0.1, 0.3])
    assert np.allclose(vn.chi_static(q) / vn.n / B.chi_mb_static(q, T, B.MD), 1, atol=2e-3)
    ch = B.chi_hole(q, np.array([0.0, 2 * np.pi * B.KB * T]), T, [(B.MD, 'H')], overlaps=False)
    assert np.allclose(ch[:, 0] / B.chi_mb_static(q, T, B.MD), 1, atol=2e-3)
    assert np.allclose(ch[:, 1] / (vn.chi(q, [2 * np.pi * B.KB * T])[:, 0] / vn.n), 1, atol=2e-3)


def test_hole_overlap_sum_rule():
    T = 135.0
    c = B.chi_hole(np.array([1e-5]), np.array([0.0]), T, B.hole_bands(T))[0, 0]
    assert abs(-c * B.KB * T - 1) < 2e-3


def test_classical_plasma():
    T = 600.0
    r = B.bgn_terms(1e15, T, hole_model='single', hole_nl=False)
    E = B.E2 * r['ks']
    for k, ref in (('mu_c', -E / 2), ('mu_ei', -E / 4), ('h_ring', -E / 2), ('h_ion', -E / 4)):
        assert abs(r[k] / ref - 1) < 0.012, (k, r[k] / ref)     # quantum corrections ~ ks/k_th = 0.008


def test_beth_uhlenbeck_weak_coupling():
    T = 135.0
    om, W = B.direction_grid()
    n = 1e19 * 1e-24
    eg = B.ElectronGas(n, T, np.array([0.0]), B.Q_GRID, om)
    r = B.hole_ion_bu(eg, W, T, 0.664, n, scale=0.02)
    assert abs(r['ratio'] - 1) < 0.03                              # third-order term ~ -0.95 x scale


def test_dft_background_screening():
    """DFT eps_M(q) (eps_si_gpaw.py): eps_b -> EPS as q -> 0, it falls monotonically, and the cubic-harmonic expansion
    (l = 0, 4, 6) built from [100], [110], [111] -- the one whose l = 0 part is the 26-point Lebedev average used for the
    interaction -- predicts the fourth direction [211]."""
    import pytest
    if not os.path.exists(B.DFT_EPS_FILE):
        pytest.skip('run eps_si_gpaw.py first')
    c, scale = B.dft_eps_fit()
    assert 0.9 < scale < 1.0                                                   # RPA@PBE eps0 is a few % above 11.7
    qq = np.linspace(0.01, 1.0, 200)
    for lab in c:
        assert np.all(np.diff(B._eps_dir(qq, c[lab])) < 0)
    old = B.BG_MODEL
    try:
        B.BG_MODEL = 'dft'
        assert abs(float(B.eps_ratio(np.array([1e-4]))[0]) - 1) < 1e-6
        q = np.array([0.1, 0.2, 0.3, 0.5])
        f = {k: 1 / B._eps_dir(q, c[k]) for k in ('100', '110', '111')}
        c4 = 2 * (f['100'] - f['110'])
        c6 = 9 * f['100'] - 36 * f['110'] + 27 * f['111']
        c0 = f['110'] + 0.1 * c4 + c6 / 105
        assert np.allclose(c0, B.LEB26[0] * f['100'] + B.LEB26[1] * f['110'] + B.LEB26[2] * f['111'])
        f211 = c0 - 0.1 * c4 + (4 / 216 - 1 / 105) * c6                      # s4 = 1/2, x^2 y^2 z^2 = 4/216 at [211]
        if '211' in c:
            # l <= 6 predicts [211] to 0.4 % up to q = 0.3; at 0.5 the l = 8 harmonic shows (1 %), so the default
            # average uses all four directions (exact to l = 8); it stays within 1 % of Lebedev-26 for q <= 0.5
            miss = np.abs(f211 * B._eps_dir(q, c['211']) - 1)
            assert np.all(miss[q <= 0.3] < 0.005) and np.all(miss < 0.015)
            f['211'] = 1 / B._eps_dir(q, c['211'])
            l8 = sum(w * f[k] for w, k in zip(B.L8W, ('100', '110', '111', '211')))
            assert abs(sum(B.L8W) - 1) < 1e-12
            assert np.allclose(1 / B.eps_ratio(q) / B.EPS, l8)
            assert np.all(np.abs(l8 / c0 - 1) < 0.01)
    finally:
        B.BG_MODEL = old


def test_exchange_pair_route():
    """The pair-function route of the exchange (used with eps(q) or form factors) equals the analytic route when both apply."""
    nv = 1e19 * 1e-24 / 6
    v = B.Valley(B.eta_of_density(nv, 135.0), 135.0)
    a = B.exchange_total(v)
    old = (B.FORM_FACTORS, dict(B._FF))
    try:
        B._FF['c'] = (0.0, 0.0, (0.0, 0.0, 0.3)); B.FORM_FACTORS = True        # pair route with form factors = 1
        assert abs(B.exchange_total(v) / a - 1) < 1e-4
    finally:
        B.FORM_FACTORS = old[0]; B._FF.clear(); B._FF.update(old[1])


def test_bloch_form_factors():
    """DFT Bloch form factors (bloch_overlap.py): the fits reproduce the computed overlaps, and F -> 1 as q -> 0."""
    import json
    import pytest
    if not os.path.exists(B.BLOCH_FILE):
        pytest.skip('run bloch_overlap.py first')
    d = json.load(open(B.BLOCH_FILE))
    assert d['cb_fit']['max_rel_err_fitted'] < 0.005 and d['cb_fit']['max_rel_err_45deg'] < 0.005
    assert d['vb_fit']['max_rel_err_fit'] < 0.01 and d['vb_fit']['max_rel_err_110_harmonic'] < 0.01
    om = np.array([[0.0, 0.0, 1.0], [0.6, 0.0, 0.8]])
    assert np.allclose(B.cb_form(np.array([1e-4]), om), 1.0, atol=1e-6)
    assert abs(float(B.vb_form(np.array([1e-4]))[0]) - 1) < 1e-6
    for p in d['cb']:
        if p['dir'] in ('l', 't'):
            o = np.array([[0.0, 0.0, 1.0]]) if p['dir'] == 'l' else np.array([[1.0, 0.0, 0.0]])
            assert abs(float(B.cb_form(np.array([p['q']]), o)[0, 0, 2]) / p['F'] - 1) < 0.005
