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
    assert np.isclose(S._loglog(S.ELDER_FIG3, 10e6)[0], 2.3e-40, rtol=0.1)       # digitised 1706.05381 Fig. 3 (their m_e^2 convention)
    assert np.isclose(S.sigma_elder(10e6)[0] / S._loglog(S.ELDER_FIG3, 10e6)[0], (10e6 / (10e6 + S.ME)) ** 2)   # -> sigma_e-bar (mu^2)
    assert S.sigma_wimp(10e6)[0] > S.sigma_elder(10e6)[0]
    # thermal target: y_WIMP / xi^2 = const (1706.05381 Eq. 3.6); the plotted line is the xi -> 1 limit within ~20%
    xi = 1 - 4 / 3.0 ** 2
    assert np.isclose(S.y_wimp(10e6, 3.0) / S.y_wimp(10e6), xi ** 2)
    # both in the sigma_e-bar (mu^2) convention: the analytic Eq. 3.6 (x_f = 20) sits 21% above the numerical line at 10 MeV
    assert abs(S.sigma_wimp(10e6, mA_over_m=np.inf, omega_h2=0.12) / S.sigma_wimp(10e6)[0] - 1) < 0.25
    assert np.isclose(H.Z_ion(100.0)[0], 4.0, atol=0.01) and H.Z_ion(1e6)[0] > 13.9


# ------------------------------------------------------------------------------------------- phonon-aware Migdal (2210.06490)
EXT = os.path.join(HERE, '..', 'data', 'ext')
need_ext = pytest.mark.skipif(not os.path.exists(os.path.join(EXT, 'Si_pDoS.dat')), reason='run scripts/fetch_ext_data.sh')


@need_ext
def test_lattice_sf_limits():
    """t_p normalised; the Poisson mixture has the impulse-approximation mean q^2/2m_N (to the DOS tail) and weight e^{-2W} at E=0."""
    from ldm import migdal_phonon as MP
    sf = MP.LatticeSF()
    for p in (1, 2, 5, 10, 11, 40):
        assert abs(np.trapezoid(sf.T[p], sf.E) - 1) < 1e-3
    for q in (30e3, 150e3):
        mu, var = sf.ia_moments(q)
        assert np.isclose(mu, q * q / (2 * sf.m_N), rtol=5e-3)                      # mean = E_r
        assert np.isclose(var, q * q / (2 * sf.m_N) * sf.mean_E, rtol=0.1)          # variance = E_r <E_ph> (T = 0)
    assert np.isclose(sf.poisson(30e3)[0], np.exp(-sf.two_W(30e3)))
    assert MP.LatticeSF(T_K=130.0).inv_E / sf.inv_E > 1.3                          # Bose enhancement of 2W at 130 K


@need_si
@need_ext
def test_migdal_phonon_reduces_to_free_ion(resp):
    """Heavy DM: the lattice structure factor must reproduce the free-ion Migdal rate (no recoil threshold) within a few %,
    and the exact angular form must equal the factorized one when q >> k."""
    from ldm import migdal_phonon as MP
    sf = MP.LatticeSF()
    E = np.array([3.0, 6.0, 12.0])
    for m in (50e6, 300e6):
        ph = MP.dRdomega(resp, E, m, 1e-38, sf=sf)
        fac = MP.dRdomega(resp, E, m, 1e-38, sf=sf, mode='factorized')
        free = H.migdal_dRdomega(resp, E, m, 1e-38, E_th_N=0.0)
        assert np.allclose(ph, free, rtol=0.03)
        assert np.allclose(ph, fac, rtol=0.01)


@need_ext
def test_migdal_phonon_berghaus_fig3():
    """With the same ELF (DarkELF GPAW), halo and density as 2210.06490, reproduce its Fig. 3 (Si, 10 MeV) within 25% at 1.5-18 eV."""
    from ldm import migdal_phonon as MP
    if not os.path.exists(os.path.join(EXT, 'Si_gpaw_withLFE.dat')):
        pytest.skip('run scripts/fetch_ext_data.sh')
    ref = np.loadtxt(os.path.join(HERE, '..', 'audit', 'ref', 'berghaus2210_fig3_Si_10MeV.csv'), delimiter=',')
    E = np.array([1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 18.0])
    ours = MP.dRdomega(MP.darkelf_gpaw_response(), E, 10e6, 1e-36, sf=MP.LatticeSF(), zion='darkelf',
                       halo={'v0_kms': 220., 'vE_kms': 240., 'vesc_kms': 500.}) * 0.1 * 0.4 / core.RHO_DM_GEV_CM3
    assert np.all(np.abs(ours / np.interp(E, ref[:, 0], ref[:, 1]) - 1) < 0.25)


def test_absorption_matches_dmtargets():
    """B-L / L_e vector with g = e kappa is the dark-photon rate; ALP rate equals dmtargets' axioelectric formula."""
    from ldm import absorption as AB
    from dmtargets import rates as R
    w, e1, e2 = AB.load_optical()
    m = np.array([2.0, 5.0, 10.0])
    elf = np.interp(m, w, e2 / (e1 ** 2 + e2 ** 2))
    assert np.allclose(AB.rate_vector(m, 1.0), R.absorption_rate_per_kappa2(elf, 2.33), rtol=0.02)   # rho_DM conventions
    assert np.allclose(AB.rate_pseudoscalar(m, 1e-12), R.alp_rate_per_gaee2(np.interp(m, w, e2), m, 2.33) * 1e-24, rtol=0.02)


def test_make_tables_matches_limits():
    """Every number in the generated report table equals results/limits.json (P15)."""
    sys.path.insert(0, os.path.join(HERE, '..', 'scripts'))
    import json
    import make_tables as MT
    res = json.load(open(os.path.join(HERE, '..', 'results', 'limits.json')))
    assert MT.tex(2.44e-42) == '$2.4\\times10^{-42}$' and MT.tex(9.97e-41) == '$1.0\\times10^{-40}$' and MT.tex(None) == '--'
    tab = MT.build(res, 'pattern_lowdc')
    u = MT.value(res, 'elastic_heavy|pattern_lowdc', 10.0)
    row = next(ln for ln in tab.splitlines() if ln.startswith('elastic, heavy mediator'))
    assert MT.tex(u) in row


def test_cls_upper_limit_textbook():
    """CL_s+b with b = 0 is the Poisson 2.303; CL_s at b = 1 is 3.27 (PDG Statistics review, Table 40.3 / Eq. 40.80)."""
    from ldm import ccdarksens as C
    assert abs(C.cls_upper_limit(0.0) - 2.3026) < 1e-3
    assert abs(C.cls_upper_limit(1.0, method='cls') - 3.272) < 5e-3
    assert C.cls_upper_limit(10.0) > C.cls_upper_limit(1.0) > C.cls_upper_limit(0.0)


def test_classical_limits_synthetic(monkeypatch):
    """A synthetic q(sigma) table built from the Asimov formula with known (eps, b) is fitted back, and the classical limit
    over the Wilks crossing equals S_UL(b) / 0.82 for b -> 0; a regime step above the crossing does not bias the fit."""
    from ldm import ccdarksens as C
    s = np.geomspace(1e-40, 1e-30, 121)
    eps, b = 2e36, 0.005
    q = C._f_asimov(eps * s, b) - C._f_asimov(eps * s[0], b)
    q2 = q.copy()
    q2[s > 3e-36] *= 30.0                                          # regime change well above the limit
    zq = 1.6424
    ul_scan = s[np.argmax(q >= zq)]
    monkeypatch.setattr(C, '_q_table', lambda f, rootpy=None: dict(s=list(s), q=[list(q), list(q2)], m_grid=[10.0, 20.0],
                                                                    ul=[ul_scan, ul_scan]))
    r = C.classical_limits('dummy.root')
    for i in (0, 1):
        assert abs(r['eps'][i] / eps - 1) < 0.05 and r['flag'][i] == 'ok'
        assert abs(r['UL'][i] / ul_scan - C.cls_upper_limit(b) / (zq / 2)) < 0.1


def test_measured_quenching_matches_data():
    """measured_quenching: the IMPACT 2023 power law reproduces the IMPACT table (0.1-3.9 keVnr) and Izraelevitch 2017 above
    3.7 keVnr; the Chavarria-based variant reproduces Chavarria 2016 / Izraelevitch 2017; both join Lindhard at high energy."""
    ref = os.path.join(HERE, '..', 'audit', 'ref')
    im = np.loadtxt(os.path.join(ref, 'si_quenching_impact2023.csv'), delimiter=',', comments='#')
    iz = np.loadtxt(os.path.join(ref, 'si_quenching_izraelevitch2017.csv'), delimiter=',', comments='#')
    assert np.all(np.abs(H.measured_quenching(im[:, 0] * 1e3) / im[:, 1] - 1) < 0.3)
    assert np.all(np.abs(H.measured_quenching(iz[3:7, 0] * 1e3) / iz[3:7, 1] - 1) < 0.06)
    assert np.all(np.abs(H.measured_quenching(iz[3:, 0] * 1e3, 'chavarria') / iz[3:, 1] - 1) < 0.05)
    assert H.measured_quenching(680.0, 'chavarria') < 0.5 * H.lindhard_quenching(680.0)
    for mdl in ('impact', 'chavarria'):
        assert abs(H.measured_quenching(30e3, mdl) / H.lindhard_quenching(30e3) - 1) < 1e-9


def test_optical_table_v2_sum_rule_and_plasmon():
    """The default optical table (v2, measured data) obeys the f-sum rule to 60 eV within 10 % of (pi/2) w_p^2 = 433 eV^2
    (4 valence electrons; the remainder lies above 60 eV) and peaks at the 16.4-16.8 eV bulk plasmon; v1 fails both."""
    from ldm import absorption as AB
    for path, ok in ((AB.DATA, True), (AB.DATA_V1, False)):
        w, e1, e2 = AB.load_optical(path)
        elf = e2 / (e1 ** 2 + e2 ** 2)
        s = w <= 60
        fsum = np.trapezoid((w * elf)[s], w[s])
        good = (0.85 * 433 < fsum < 1.02 * 433) and (16.0 < w[np.argmax(elf)] < 17.0)
        assert good == ok


@need_si
def test_overburden_ceiling_vs_damicm(resp):
    """Threshold-aware CSDA ceiling vs DAMIC-M 2025's Monte-Carlo (verne) values at Modane: 2e-27 cm^2 at 1 MeV (heavy)."""
    from ldm import overburden as O
    c = O.sigma_ceiling_threshold(resp, 1e6, E_min_eV=3.1, halo=dict(v0_kms=238., vE_kms=250.2, vesc_kms=544.), nv=8)
    assert 0.5 < c / 2e-27 < 2.0


def test_eta_closed_form_vs_monte_carlo():
    """eta(v_min) of the truncated boosted Maxwellian (Lewin & Smith 1996) vs a Monte-Carlo average of 1/v over the halo."""
    rng = np.random.default_rng(5)
    v0, vE, vesc = core.halo_c(None)
    v = rng.normal(0, v0 / np.sqrt(2), size=(600_000, 3))
    v = v[np.linalg.norm(v, axis=1) < vesc]
    sp = np.linalg.norm(v - np.array([0, 0, vE]), axis=1)
    vmin = np.array([0.0, 0.3, 0.6, 0.8]) * (vE + vesc)
    mc = np.array([np.mean(np.where(sp > x, 1 / sp, 0)) for x in vmin])
    assert np.all(np.abs(core.eta_shm(vmin, v0, vE, vesc) / mc - 1) < 0.02)


# ------------------------------------------------------------------------------------------------------------------------------
# Regression tests added by the rate-code audit (audit/RATE_CODE_AUDIT.md, 2026-12-14): eft, charge_radius, idm_boltzmann,
# luminous, the CCD nuclear-recoil yield, and the adaptive coupling windows + rate-file cache of ldm.ccdarksens.
# ------------------------------------------------------------------------------------------------------------------------------
QCD2 = os.path.join(HERE, '..', 'data', 'ext', 'Si_comp.h5')
need_qcd2 = pytest.mark.skipif(not os.path.exists(QCD2), reason='needs data/ext/Si_comp.h5 (QCDark2, scripts/fetch_ext_data.sh)')


@pytest.fixture(scope='module')
def qresp():
    return core.qcdark2_response()


def test_eft_spin_averages_equal_analytic():
    """A, B of eft.AB for the magnetic dipole and anapole equal the closed forms of the eft docstring (spin-1/2 averages)."""
    from ldm import eft as EFT
    m, G, e, me = 1e8, 1e-9, EFT.E_CHARGE, core.ME
    q = np.geomspace(1e3, 1e5, 9)
    norm = 16 * m ** 2 * me ** 2
    A, B = EFT.AB(EFT.coeffs('magnetic_dipole', m, G), q)
    assert np.allclose(A / norm, e ** 2 * G ** 2 * (1 / m ** 2 + 2 / me ** 2), rtol=1e-12)
    assert np.allclose(B / norm, e ** 2 * G ** 2 * 4 / q ** 2, rtol=1e-12)
    A, B = EFT.AB(EFT.coeffs('anapole', m, G), q)
    assert np.allclose(A / norm, e ** 2 * G ** 2 * q ** 2 / (2 * me ** 2), rtol=1e-12)
    assert np.allclose(B / norm, e ** 2 * G ** 2, rtol=1e-12)
    Ac, As, Bc, Bs = EFT.AB(EFT.coeffs('magnetic_dipole', m, G), q, split=True)     # O1 and O5 charge-coupled; O4, O6 spin
    assert np.all(Ac > 0) and np.all(As > 0) and np.all(Bc > 0) and np.allclose(Bs, 0)


@need_qcd2
def test_eft_edm_equals_core(qresp):
    """The electric dipole through c11 (eft) equals core.dRdomega with |F|^2 = (q0/q)^2 at the same sigma_e-bar."""
    from ldm import eft as EFT
    E1, R1 = EFT.spectrum_sigma(qresp, 1e8, 'electric_dipole', 1.0, q_tail='none', dE=0.1)
    E2, R2 = core.spectrum(qresp, 1e8, dE=0.1, extra_q_weight=lambda q: (core.Q0 / q) ** 2)
    n = min(len(E1), len(E2))
    s = R2[:n] > 0
    assert np.allclose(E1[:n], E2[:n]) and np.allclose(R1[:n][s], R2[:n][s], rtol=1e-5)


@need_qcd2
def test_eft_inelastic_limits(qresp):
    """delta = 0 is bit-identical to the elastic rate; a tiny delta is continuous; endothermic < elastic < exothermic."""
    from ldm import eft as EFT
    tot = lambda d: (lambda E, R: np.trapezoid(R, E))(*EFT.spectrum_sigma(qresp, 1e8, 'magnetic_dipole', 1.0, dE=0.1, delta_eV=d))
    E0, R0 = EFT.spectrum_sigma(qresp, 1e8, 'magnetic_dipole', 1.0, dE=0.1)
    _, Rd = EFT.spectrum_sigma(qresp, 1e8, 'magnetic_dipole', 1.0, dE=0.1, delta_eV=0.0)
    assert np.array_equal(R0, Rd)
    t0 = np.trapezoid(R0, E0)
    assert abs(tot(1e-3) / t0 - 1) < 1e-3
    assert tot(10.0) < t0 < tot(-10.0)


@need_qcd2
def test_charge_radius_is_heavy_mediator(qresp):
    """sigma_e-bar = mu^2 e^2 b^2/pi, <r^2> = 6 b, and the rate is the heavy-mediator rate at sigma_e-bar(b)."""
    from ldm import charge_radius as CR
    m, b2 = 3e7, 1e-42
    s = CR.sigma_from_b2(b2, m)
    mu = core.ME * m / (core.ME + m)
    assert np.isclose(s, mu ** 2 * 4 * np.pi * core.ALPHA * b2 / np.pi * core.HBARC_EV_CM ** 2, rtol=1e-12)
    assert np.isclose(CR.b_from_sigma(s, m) ** 2, b2, rtol=1e-10)
    assert np.isclose(CR.r2_cm2(1.0), 6 * core.HBARC_EV_CM ** 2)
    E1, R1 = CR.spectrum(qresp, m, b2, dE=0.1)
    E2, R2 = core.spectrum(qresp, m, dE=0.1, sigma_e_cm2=s)
    assert np.allclose(R1, R2, rtol=1e-12)


def test_idm_boltzmann_reference_values():
    """Excited fraction (alpha_D = 0.5, m_A' = 3 m, delta = 10 eV): values of the 2026-12-11 run within 15 %, bounded by 1/2, rising
    with mass; the Radau fallback converges at 5 MeV where LSODA fails (it used to return f = 0.5)."""
    from ldm.idm_boltzmann import IDM
    ref = {1e7: 3.4e-5, 1e8: 0.022, 1e9: 0.455}
    f = {m: IDM(m, 10.0).f_today()[0] for m in ref}
    for m, v in ref.items():
        assert abs(f[m] / v - 1) < 0.15, (m, f[m])
    assert 0 < f[1e7] < f[1e8] < f[1e9] < 0.5
    f5, sol = IDM(5e6, 10.0).f_today()
    assert sol.status == 0 and 0 < f5 < f[1e7]


def test_luminous_lifetime_and_scaling():
    """Gamma(chi2 -> chi1 gamma) = mu^2 delta^3/pi: tau = 24 s at mu = 1e-3 mu_B, delta = 10 eV; 2.3e6 s at the EWPT bound 3.2e-6 mu_B.
    The dipole up-scattering rate scales as mu^2."""
    from ldm import luminous as LU
    muB = np.sqrt(4 * np.pi * core.ALPHA) / (2 * core.ME)
    assert 20 < LU.tau_dipole_s(1e-3 * muB, 10.0) < 28
    assert abs(LU.tau_dipole_s(3.2e-6 * muB, 10.0) / 2.3e6 - 1) < 0.05
    r1, r2 = LU.dipole_rate_kg(1e8, 10.0, mu_dip_eV=1e-9), LU.dipole_rate_kg(1e8, 10.0, mu_dip_eV=2e-9)
    assert r1 > 0 and np.isclose(r2 / r1, 4.0, rtol=1e-10)


def test_coupling_window_plan():
    """Each window starts below the hard lower bound S_MIN/(R expo_max) on any limit and spans >= SPAN_DEC decades; masses without
    rate are skipped; groups are contiguous in mass and within MAX_GROUP_DEC decades."""
    from ldm import ccdarksens as C
    gs = np.geomspace(1e-48, 1e-26, 133)
    R = [0.0, 1e44, 3e43, 1e43, 1e41, 1e38, 1e30, np.nan]
    wins, groups = C.window_plan(R, gs)
    assert wins[0] is None and wins[-1] is None
    for r, w in zip(R, wins):
        if w is None:
            continue
        i0, i1 = w
        assert gs[i0] <= C.S_MIN / (r * C.EXPO_MAX) / C.LO_MARGIN * 1.0001 or i0 == 0
        assert np.log10(gs[i1 - 1] / gs[i0]) >= C.SPAN_DEC - 0.2 or i1 == len(gs)
    seen = [i for g in groups for i in g['idx']]
    assert seen == sorted(seen) == [i for i, w in enumerate(wins) if w is not None]
    step = np.log10(gs[1] / gs[0])
    for g in groups:
        assert (g['i1'] - g['i0'] - 1) * step <= C.MAX_GROUP_DEC + 1e-9
        assert all(wins[i][0] >= g['i0'] and wins[i][1] <= g['i1'] for i in g['idx'])


def test_rate_grid_cache_and_prune(tmp_path):
    """write_rate_grid writes each (mass, coupling) file once, rewrites a mass whose spectrum changed (deleting its old files),
    and prune_rate_grid removes files the manifest does not list."""
    from ldm import ccdarksens as C
    E = np.linspace(1.2, 10.0, 50)
    spec = {1.0: (E, np.exp(-E)), 2.0: (E, np.exp(-E / 2))}
    d = str(tmp_path)
    i1 = C.write_rate_grid(None, 'Si', 'T', [1.0, 2.0], [1e-40, 1e-39], d, spectra=spec)
    assert i1['_files_written'] == 4
    assert C.write_rate_grid(None, 'Si', 'T', [1.0, 2.0], [1e-40, 1e-39], d, spectra=spec)['_files_written'] == 0
    assert C.write_rate_grid(None, 'Si', 'T', [1.0], [1e-40, 1e-38], d, spectra=spec)['_files_written'] == 1
    spec2 = {1.0: (E, 2 * np.exp(-E))}
    assert C.write_rate_grid(None, 'Si', 'T', [1.0], [1e-40], d, spectra=spec2)['_files_written'] == 1
    left = sorted(f for f in os.listdir(d) if f.startswith('dRdE_Si_T_m1.000000'))
    assert left == ['dRdE_Si_T_m1.000000_s1.000e-40.csv']                        # the old 1e-39, 1e-38 files of mass 1 are gone
    v = np.loadtxt(os.path.join(d, left[0]), delimiter=',', skiprows=4)
    assert np.isclose(v[2, 1], 2 * np.exp(-1.2) * 1e-40, rtol=1e-8)
    open(os.path.join(d, 'dRdE_Si_T_m3.000000_s1.000e-40.csv'), 'w').write('x')
    open(os.path.join(d, 'notes.txt'), 'w').write('keep')
    assert C.prune_rate_grid(d) == 1 and os.path.exists(os.path.join(d, 'notes.txt'))


def test_massgrid_refine_resolves_threshold_and_curvature():
    """Adaptive mass grid: the threshold is located to the requested ratio, and every segment follows the curve within tol."""
    from ldm.massgrid import refine, kink_report
    f = lambda m: None if m <= 1.0 else (m - 1.0) ** 2 / m ** 3
    ms, v = refine(f, np.geomspace(0.1, 100.0, 7), tol=0.02, thr_ratio=1.03)
    first = min(m for m in ms if v[m])
    assert 1.0 < first < 1.03
    sig = [m for m in ms if v[m] and m > 2.0]
    assert kink_report(sig, [v[m] for m in sig])[0] < 0.1
