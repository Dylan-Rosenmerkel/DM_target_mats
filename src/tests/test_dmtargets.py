import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dmtargets import constants as C, halo, rates as R, dielectric as D, thermal as T, hydrogenic as H
from dmtargets.radioactivity import specific_activity


def test_eta_normalisation():
    # <v> from eta must be a few hundred km/s
    v = np.linspace(0, C.vE + C.vesc, 20000)
    et = halo.eta(v)
    vavg = np.trapezoid(v**2 * (-np.gradient(et, v[1] - v[0])), v) * C.c_kms
    assert 250 < vavg < 400


def test_scatter_rate_free_electron_limit():
    """ELF of free electrons at rest must reproduce n_e sigma <v> (heavy mediator)."""
    n = 1e23 / C.cm**3
    rhoT = 2.0

    def elf(Q, W):
        w0 = Q**2 / (2 * C.m_e); s = 0.02 * w0
        return 4 * np.pi**2 * C.alpha * n / Q**2 * np.exp(-(W - w0) ** 2 / (2 * s**2)) / np.sqrt(2 * np.pi) / s

    m = 1e7
    mu = m * C.m_e / (m + C.m_e); vmax = C.vE + C.vesc
    wg = np.geomspace(1e-4, 2 * mu**2 * vmax**2 / C.m_e * 1.05, 6000)
    qg = np.geomspace(1, 2 * mu * vmax * 1.05, 3000)
    r = R.scatter_rate_per_sigma(elf, m, rhoT, "heavy", q_grid=qg, w_grid=wg)
    v = np.linspace(0, vmax, 20000)
    vavg = np.trapezoid(v**2 * (-np.gradient(halo.eta(v), v[1] - v[0])), v)
    an = C.rho_chi / m * n * C.cm**2 * vavg / (rhoT * C.gram / C.cm**3) * C.kg * C.year
    assert abs(r / an - 1) < 0.01


def test_mermin_fsum():
    n = 1.8e23 / C.cm**3
    wp = D.plasma_frequency(n)
    w = np.linspace(0.01, 60, 60000)
    W = D.elf(D.mermin(2000.0, w, n, 0.5))
    assert abs(np.trapezoid(w * W, w) / (np.pi * wp**2 / 2) - 1) < 0.02


def test_layered_optical_conductivity():
    """Per-sheet sigma(w) = g e^2/16 (1 + 4 Delta^2/w^2) above the gap (HL units)."""
    Delta, d, g = 0.01, 9 * C.Angstrom, 2
    w = np.array([0.025, 0.05, 0.2])
    G = D._layered_G(w**2, 2 * Delta, 0.5)
    im_eps = 4 * np.pi * C.alpha / d * g / (16 * np.pi) * G.imag
    sig = d * w * im_eps
    expected = g * 4 * np.pi * C.alpha / 16 * (1 + 4 * Delta**2 / w**2)
    assert np.allclose(sig, expected, rtol=1e-6)


def test_dirac_kinematic_forbidden():
    """Interband scattering near a Dirac point is forbidden for v_F > v_DM,max."""
    elf = lambda Q, W: D.elf(D.dirac_eps(Q, W, 4.0e-3, 0.01, 15, 2, 200.0))
    r = R.scatter_rate_per_sigma(elf, 1e5, 6.0, "light", E_th=0.02)
    assert r == 0.0 or np.isclose(r, 0.0)


def test_thermal_and_hydrogenic():
    assert 2.5e19 < T.eff_dos(300, 1.09) < 3.2e19
    assert 0.5e10 < T.n_intrinsic(1.12, 300, 1.09, 1.15) < 2e10
    assert abs(H.ionization_energy(0.26, 11.7) - 0.0258) < 1e-3


def test_radioactivity():
    assert specific_activity("SrSn2As2")[0] == 0
    a, _ = specific_activity("InSb")
    assert 100 < a < 140
