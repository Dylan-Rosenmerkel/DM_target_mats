"""Energy loss of halo DM in the rock above the detector: the large-cross-section ceiling of an underground exclusion.

Strongly interacting light DM (SIMP/ELDER bands, large sigma_e) can lose its kinetic energy in the overburden before reaching the
CCD, so an underground experiment excludes a band sigma_floor < sigma < sigma_ceiling, not everything above the floor
(Emken, Essig, Kouvaris & Sholapurkar, JCAP 09 (2019) 070, arXiv:1905.06348, do this with Monte-Carlo transport, DaMaSCUS-CRUST).
Here: continuous-slowing-down estimate along a straight vertical path, the same approach as millicharge/mcp/attenuation.py; it
places the ceiling within a factor of a few in sigma (Monte-Carlo transport finds diffusion lets some particles through).

For a dark-photon (vector) mediator coupled to electric charge, the DM interacts with electrons *and* protons:
  electronic: dE/dx_e = (1/v) Integral domega omega dGamma/domega,
              dGamma/domega = sigma_e / (8 pi^2 alpha mu_e^2 v) Integral_{q-}^{q+} dq q^3 |F(q)|^2 W(q, omega)
              (the scattering kernel of core.dRdomega for one particle at speed v; a Si loss function scaled to rock density)
  nuclear:    dE/dx_N = n_N sigma_N <E_R>,  sigma_N = sigma_p Z^2 (mu_N/mu_p)^2 (coherent),
              sigma_p = sigma_e (mu_p/mu_e)^2 (heavy mediator), <E_R F^2>: flat recoil spectrum to 2 mu_N^2 v^2/m_N with the
              Thomas-Fermi atomic screening F = (qa)^2/(1+(qa)^2) (an atom is neutral for q << 1/a)
sigma_ceiling(m): sigma_e at which the energy lost over the rock column equals m v^2/2 at v = v_E (typical halo speed).
"""
import numpy as np

from . import core
from .core import ALPHA, ME, AMU, CM, GRAM, C_CM_S, reduced_mass

MP = 938.272088e6


def electronic_stopping(resp, m_chi_eV, v, sigma_e_cm2=1.0, m_med_eV=np.inf, nomega=240, nq=240):
    """dE/dx [eV/cm] in the response's material for sigma_e-bar = sigma_e_cm2."""
    tab = resp['table']
    mu = reduced_mass(m_chi_eV, ME)
    wmax = min(0.5 * m_chi_eV * v * v, resp['omega_max_eV'])
    if wmax <= resp['E_gap_eV']:
        return 0.0
    ws = np.linspace(resp['E_gap_eV'], wmax, nomega)
    inner = np.zeros_like(ws)
    for i, w in enumerate(ws):
        s = np.sqrt(max(1 - 2 * w / (m_chi_eV * v * v), 0.0))
        q = np.geomspace(max(m_chi_eV * v * (1 - s), 1e-3), m_chi_eV * v * (1 + s), nq)
        inner[i] = np.trapezoid(q ** 4 * core.F_med(q, m_med_eV) ** 2 * tab(q, np.full_like(q, w)), np.log(q))
    dGdw = sigma_e_cm2 * CM ** 2 / (8 * np.pi ** 2 * ALPHA * mu ** 2 * v) * inner
    return float(np.trapezoid(ws * dGdw, ws) / v) * CM                         # eV per (1/eV) -> eV per cm


def nuclear_stopping(m_chi_eV, v, sigma_e_cm2=1.0, Z=11.0, A=22.0, rho_g_cm3=2.65, proton_coupling=1.0, m_med_eV=np.inf):
    """dE/dx [eV/cm] from coherent scattering on nuclei of standard rock (vector mediator coupled to charge; the mediator form
    factor |F_med(q)|^2 = (q0^2 + m^2)^2/(q^2 + m^2)^2 relative to q0 = alpha m_e enters the recoil average)."""
    MN = A * AMU
    nN = rho_g_cm3 * GRAM / CM ** 3 / MN
    mu_e, mu_p, mu_N = reduced_mass(m_chi_eV, ME), reduced_mass(m_chi_eV, MP), reduced_mass(m_chi_eV, MN)
    sig_p = sigma_e_cm2 * CM ** 2 * (mu_p / mu_e) ** 2 * proton_coupling ** 2
    sig_N = sig_p * Z ** 2 * (mu_N / mu_p) ** 2
    # <E_R F^2>: recoil spectrum flat in E_R up to E_max = 2 mu_N^2 v^2/m_N, times the atomic screening form factor
    # F(q) = (q a)^2 / (1 + (q a)^2), a = 0.8853 a0 Z^-1/3 (Thomas-Fermi radius; the electron cloud cancels the nuclear
    # charge for q << 1/a: an atom is neutral to a mediator that couples to electric charge)
    Emax = 2 * mu_N ** 2 * v * v / MN
    a = 0.8853 / (ALPHA * ME) * Z ** (-1 / 3)
    ER = np.linspace(0, Emax, 400)
    qa2 = 2 * MN * ER * a * a
    qN = np.sqrt(2 * MN * np.maximum(ER, 1e-30))
    mean = np.trapezoid(ER * (qa2 / (1 + qa2)) ** 2 * core.F_med(qN, m_med_eV) ** 2, ER) / Emax
    return float(nN * sig_N * mean) * CM


def sigma_ceiling(resp, m_chi_eV, depth_mwe=4800.0, rho_rock=2.65, v_kms=253.7, m_med_eV=np.inf, proton_coupling=1.0):
    """sigma_e-bar [cm^2] above which halo DM is stopped in the overburden (Modane, DAMIC-M: ~4800 m w.e.).
    proton_coupling = 0 for a leptophilic mediator (electron stopping only)."""
    v = v_kms * 1e5 / C_CM_S
    L = depth_mwe * 100.0 / rho_rock
    scale = rho_rock / resp['density_g_cm3']
    S1 = electronic_stopping(resp, m_chi_eV, v, 1.0, m_med_eV) * scale \
        + nuclear_stopping(m_chi_eV, v, 1.0, rho_g_cm3=rho_rock, proton_coupling=proton_coupling, m_med_eV=m_med_eV)
    return 0.5 * m_chi_eV * v * v / (S1 * L) if S1 > 0 else np.inf


def sigma_ceiling_threshold(resp, m_chi_eV, E_min_eV=4.7, depth_mwe=4800.0, rho_rock=2.65, m_med_eV=np.inf, proton_coupling=1.0,
                            halo=None, nv=14):
    """Threshold-aware ceiling: the fastest halo particles (v_max = v_E + v_esc) start with E_i = m v_max^2/2 and must reach the
    CCD with kinetic energy >= E_min (they can then deposit E_min, e.g. 4.7 eV ~ two pairs). Continuous slowing down with the
    speed-dependent stopping power along a vertical path: sigma_c = (1/L) Int_{E_min}^{E_i} dE / S1(E), S1 = dE/dx at sigma = 1.
    Returns 0 when E_i < E_min (no sensitivity). Still a straight-line, no-diffusion estimate (cf. Emken et al. 2019)."""
    v0, vE, vesc = core.halo_c(halo)
    vmax = vE + vesc
    Ei = 0.5 * m_chi_eV * vmax ** 2
    if Ei <= E_min_eV:
        return 0.0
    L = depth_mwe * 100.0 / rho_rock
    scale = rho_rock / resp['density_g_cm3']
    Es = np.geomspace(E_min_eV, Ei, nv)
    S = np.array([electronic_stopping(resp, m_chi_eV, np.sqrt(2 * e / m_chi_eV), 1.0, m_med_eV) * scale
                  + nuclear_stopping(m_chi_eV, np.sqrt(2 * e / m_chi_eV), 1.0, rho_g_cm3=rho_rock, proton_coupling=proton_coupling,
                                     m_med_eV=m_med_eV) for e in Es])
    if np.any(S <= 0):
        S = np.where(S > 0, S, np.min(S[S > 0]) if np.any(S > 0) else np.inf)
    return float(np.trapezoid(1.0 / S, Es) / L)
