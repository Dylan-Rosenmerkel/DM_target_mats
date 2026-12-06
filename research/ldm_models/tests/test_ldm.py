"""Tests for research/ldm_models (run: python -m pytest research/ldm_models/tests)."""
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from ldm import core, inelastic as I, higgs_portal as H     # noqa: E402

SI = core.dmt_expand(core.SI_RESPONSE)
need_si = pytest.mark.skipif(not os.path.exists(SI), reason='needs the Si loss-function package (dmchain Si darkelf_recipe)')


@pytest.fixture(scope='module')
def resp():
    return core.si_response()


@need_si
def test_light_mediator_equals_millicharge(resp):
    """F_med = (q0/q)^2 with sigma_e = 16 pi alpha^2 Q^2 mu^2/q0^4 must reproduce the millicharge module exactly."""
    from mcp import rates as M
    E = np.array([2.0, 5.0, 12.0])
    for m in (10e6, 100e6):
        a = core.dRdomega(resp, E, m, M.sigma_e_equivalent(1e-10, m), m_med_eV=0.0)
        b = M.dRdomega(resp, E, m, 1e-10)
        assert np.allclose(a, b, rtol=3e-3)


@need_si
def test_heavy_total_equals_dmtargets(resp):
    from dmtargets import rates as R
    from mcp.rates import eta_shm, halo_c
    m = 10e6
    E, d = core.spectrum(resp, m)
    ref = R.scatter_rate_per_sigma(resp['table'], m, resp['density_g_cm3'], mediator='heavy', E_th=resp['E_gap_eV'],
                                   eta_fn=lambda v: eta_shm(v, *halo_c()))
    assert abs(np.trapezoid(d, E) / ref - 1) < 0.01


def test_q_window_kinematics():
    """Every q in the window satisfies |v_min| <= v_max, and the endpoints saturate it."""
    vmax = 2.6e-3
    for m, e, d in ((1e6, 2.0, 0.0), (1e6, 5.0, -10.0), (1e5, 2.0, -30.0), (1e8, 10.0, 3.0)):
        lo, hi = core.q_window(e, m, d, vmax)
        q = np.geomspace(lo * 1.0001, hi * 0.9999, 50)
        assert np.all(core.vmin_inel(q, e, m, d) <= vmax * (1 + 1e-6))
        assert np.isclose(core.vmin_inel(hi, e, m, d), vmax, rtol=1e-4)


@need_si
def test_inelastic_limits(resp):
    m = 10e6
    E0, R0 = core.spectrum(resp, m)
    Ed, Rd = I.spectrum(resp, m, 1e-6)
    assert np.isclose(np.trapezoid(Rd, Ed), np.trapezoid(R0, E0), rtol=1e-3)      # delta -> 0 is elastic
    Ee, Re = I.spectrum(resp, 50e3, -20.0)                                          # 50 keV: elastic is below the gap
    assert core.spectrum(resp, 50e3)[0].size == 0 and np.trapezoid(Re, Ee) > 0
    assert abs(Ee[np.argmax(Re)] - 20.0) < 8.0                                      # line near |delta| (pulled down by DM recoil)
    assert I.spectrum(resp, 1e6, 10.0)[0].size == 0                                 # endothermic: 1 MeV cannot pay 10 eV
    assert np.isclose(I.endothermic_mass_threshold(0.0, 1.12) / 1e3, 2 * 1.12 / sum(core.halo_c()[1:]) ** 2 / 1e3)


def test_higgs_portal_ratio():
    """sigma_e/sigma_n = (m_e/(f_N m_N))^2 (mu_e/mu_n)^2 for a heavy mediator (m_phi >> q0)."""
    m, mphi = 100e6, 1e9
    r = H.sigma_e_over_sigma_n(m, mphi)
    want = (core.ME / (H.F_N * H.M_NUCLEON)) ** 2 * (core.reduced_mass(m, core.ME) / core.reduced_mass(m, H.M_NUCLEON)) ** 2
    assert np.isclose(r, want, rtol=1e-6)


def test_lindhard_si():
    assert 0.25 < H.lindhard_quenching(10e3) < 0.35    # ~0.30 at 10 keVnr in Si (Lindhard)


def test_fermionic_absorption_free_electron_limit():
    """Loss function of free electrons at rest -> Gamma = n_e sigma_e/(1 + q/m_e) (Dror et al. reference cross section)."""
    from ldm import fermionic_absorption as F
    from mcp.rates import response_from_arrays
    from mcp.constants import ALPHA, ME, HBARC_EV_A, CM, GRAM, KG, YEAR, RHO_DM_GEV_CM3
    n_e, rho = 1e22 / CM ** 3, 2.33
    qg, wg = np.geomspace(500., 8000., 1500), np.linspace(0.2, 100., 4000)
    Q, Wg = np.meshgrid(qg, wg, indexing='ij')
    w0 = Q ** 2 / (2 * ME); s = 0.01 * w0
    W = 4 * np.pi ** 2 * ALPHA * n_e / Q ** 2 * np.exp(-0.5 * ((Wg - w0) / s) ** 2) / (np.sqrt(2 * np.pi) * s)
    resp = response_from_arrays(qg / HBARC_EV_A, wg, W, 0.0, rho)
    m = 3e3
    E = np.linspace(0.2, 99, 8000)
    R = F.dRdomega(resp, E, m, 1e-40)
    q = m - E[np.argmax(R)]
    want = RHO_DM_GEV_CM3 * 1e9 / CM ** 3 / m / (rho * GRAM / CM ** 3) * n_e * 1e-40 * CM ** 2 / (1 + q / ME) * KG * YEAR
    assert abs(np.trapezoid(R, E) / want - 1) < 0.03


def test_simp_band_and_migdal():
    from ldm import simp as S
    assert np.isclose(S.sigma_elder(10e6)[0], 3e-40)
    assert S.sigma_wimp(10e6) > S.sigma_elder(10e6)[0]
    assert np.isclose(H.Z_ion(100.0)[0], 4.0, atol=0.01) and H.Z_ion(1e6)[0] > 13.9
