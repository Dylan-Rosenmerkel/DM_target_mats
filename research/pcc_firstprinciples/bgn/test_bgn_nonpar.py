"""Tests of the opt-in non-parabolic electron gas (bgn_nonpar.py). Run: python -m pytest research/pcc_firstprinciples/bgn/test_bgn_nonpar.py
(~3-5 min; the existing limits of bgn_rpa are in test_bgn_rpa.py and are untouched).

- parabolic limit: every piece of bgn_nonpar with P(E) = E (and Kane with alpha -> 0) reproduces bgn_rpa;
- the dispersion: inversion of P, monotonicity, P'(0) = 1;
- density: n from the k-grid of NPValley = n from the DOS (P/CE)^(3/2) on an independent energy grid, and eta_of_density_np
  inverts it; the 'dft/table' dispersion reproduces the first-principles valley DOS of np_bands.py (relative to its band bottom)
  in the electron density at given eta;
- the analytic angular integral of the non-parabolic Lindhard function against brute-force quadrature in cos(theta);
- static q -> 0 limit chi = -dn/dmu (Thomas-Fermi) for the non-parabolic valley.
"""
import json
import os
import sys

import numpy as np
import pytest
from scipy.special import expit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bgn_rpa as B  # noqa: E402
import bgn_nonpar as N  # noqa: E402

HAVE_BANDS = os.path.exists(N.BANDS_FILE)


def disps():
    out = [N.Dispersion((0.8, 0.0, 0.0), ec=None, label='kane0.8')]
    if HAVE_BANDS:
        out.append(N.Dispersion.from_fit('dft', 'table'))
    return out


def test_dispersion_inversion():
    k = np.linspace(0, 0.6, 3001)
    assert np.allclose(N.DISP_PAR.E_of_k(k), B.CE * k ** 2, rtol=0, atol=1e-15)
    for d in disps():
        E = d.E_of_k(k)
        assert np.max(np.abs(d.P(E) - d.c * k ** 2)) < 1e-13
        assert np.all(np.diff(E) > 0)
        assert abs(float(d.dP(np.array([0.0]))[0]) - 1) < 1e-12


def test_parabolic_limit_valley():
    for T, eta in ((20.0, 40.0), (300.0, 2.0), (300.0, -3.0)):
        v = B.Valley(eta, T); w = N.NPValley(eta, T, N.DISP_PAR)
        assert w.n == v.n
        assert abs(w.fx() / v.fx() - 1) < 1e-12
        q = np.logspace(-2.5, 0.3, 30)
        nus = np.array([2 * np.pi * B.KB * T, 0.2, 50.0, 3000.0])
        assert np.allclose(w.chi(q, nus), v.chi(q, nus), rtol=1e-8, atol=0)
        assert np.allclose(w.chi_static(q), v.chi_static(q), rtol=2e-5, atol=0)
    # Kane with alpha -> 0 is continuous with the parabola
    w = N.NPValley(2.0, 300.0, N.Dispersion((1e-7, 0, 0), ec=None)); v = B.Valley(2.0, 300.0)
    q = np.logspace(-2, 0, 10)
    assert np.allclose(w.chi(q, [0.0, 0.3]), v.chi(q, [0.0, 0.3]), rtol=1e-5)


def test_parabolic_limit_exchange_pair_route():
    nv = 1e19 * 1e-24 / 6
    v = B.Valley(B.eta_of_density(nv, 135.0), 135.0)
    w = N.NPValley(v.eta, 135.0, N.DISP_PAR)
    old = B.BG_MODEL
    try:
        B.BG_MODEL = 'resta'                                                   # forces the pair route
        assert abs(N.exchange_total_np(w) / B.exchange_total(v) - 1) < 1e-12
    finally:
        B.BG_MODEL = old


def test_density_from_dos():
    for d in disps():
        for T, eta in ((20.0, 60.0), (300.0, 3.0), (135.0, -2.0)):
            w = N.NPValley(eta, T, d)
            E = np.linspace(0, (max(eta, 0) + 50) * B.KB * T, 200001)
            k3 = (d.P(E) / d.c) ** 1.5
            n_dos = np.trapezoid(expit(eta - E / (B.KB * T)) * np.gradient(k3, E), E) / (3 * np.pi ** 2)
            assert abs(w.n / n_dos - 1) < 2e-4, (d.label, T, eta, w.n / n_dos - 1)
            assert abs(N.eta_of_density_np(w.n, T, d) - eta) < 1e-3 * max(1, abs(eta))


@pytest.mark.skipif(not HAVE_BANDS, reason='run np_bands.py first')
def test_table_reproduces_first_principles_dos():
    """Electron density at given eta from the table dispersion vs the ray-counted DFT valley DOS (np_bands.py), both
    relative to the band bottom (mass md, shape / s_ref): within 1 % (the knot interpolation error)."""
    bd = json.load(open(N.BANDS_FILE))['dft']
    d = N.Dispersion.from_fit('dft', 'table')
    E = np.concatenate([[0.0], np.array(bd['E'])])
    s = np.array(bd['s']) / bd['fits']['table']['s0']
    k3 = np.concatenate([[0.0], (E[1:] * s / d.c) ** 1.5])                  # (k~_eq)^3 in BGN units
    for T, eta in ((300.0, 2.5), (300.0, 4.0), (20.0, 30.0), (20.0, 60.0)):
        f = expit(eta - E / (B.KB * T))
        n_fp = np.trapezoid(f * np.gradient(k3, E), E) / (3 * np.pi ** 2)
        n_tab = N.NPValley(eta, T, d).n
        assert abs(n_tab / n_fp - 1) < 0.01, (T, eta, n_tab / n_fp - 1)


def test_angular_integral_bruteforce():
    """g(k, q, nu) = int_{-1}^{1} dc D/(nu^2 + D^2), D = E(k) - E(|k + q|): analytic pieces vs Gauss-Legendre in c."""
    c, wc = np.polynomial.legendre.leggauss(4000)
    for d in disps():
        w = N.NPValley(3.0, 300.0, d, nk=200)
        k = w.k[1:][::20]
        for qq in (0.02, 0.1, 0.4):
            Ek, Elo, Ehi = w._limits(np.array([qq]))
            pieces = w._pieces(Ek, Elo, Ehi)
            for nu in (0.01, 0.3, 50.0):
                g = w._g_sum(Ek.shape, pieces, nu)[0, 1:][::20] / (2 * k * qq * d.c)
                u = np.sqrt(k[:, None] ** 2 + qq ** 2 + 2 * k[:, None] * qq * c[None, :])
                D = d.E_of_k(k)[:, None] - d.E_of_k(u)
                ref = np.sum(wc * D / (nu ** 2 + D ** 2), axis=1)
                assert np.allclose(g, ref, rtol=2e-6, atol=1e-9 * np.max(np.abs(ref))), (d.label, qq, nu)


def test_static_thomas_fermi_limit():
    for d in disps():
        for T, eta in ((300.0, 2.5), (20.0, 50.0)):
            w = N.NPValley(eta, T, d)
            dd = 1e-3
            dn = (N.NPValley(eta + dd, T, d).n - N.NPValley(eta - dd, T, d).n) / (2 * dd * B.KB * T)
            c0 = w.chi_static(np.array([3e-3]))[0]
            assert abs(c0 / -dn - 1) < 2e-3, (d.label, T, c0 / -dn - 1)


def test_parabolic_limit_bgn_terms():
    """Whole calculation (const background, one point): bgn_terms_np with P(E) = E equals bgn_rpa.bgn_terms."""
    a = B.bgn_terms(3e19, 135.0)
    b = N.bgn_terms_np(3e19, 135.0, disp=N.DISP_PAR)
    for k in ('mu_x', 'mu_c', 'mu_ei', 'h_ring', 'h_ion', 'dEg'):
        assert abs(a[k] - b[k]) < 2e-6, (k, a[k], b[k])                       # eV
    assert abs(a['eta'] - b['eta']) < 1e-9
