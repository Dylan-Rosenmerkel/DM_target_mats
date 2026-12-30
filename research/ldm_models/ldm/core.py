"""Generic DM-electron scattering rate from a target's loss function, with a massive mediator and inelastic kinematics.

One formula covers every scattering model in this package (Higgs-portal scalar, dark photon, inelastic DM, SIMP/ELDER).
The DM particle chi_in (mass m_chi) scatters into chi_out (mass m_chi + delta), depositing energy omega and momentum q in the
target. Energy conservation (non-relativistic, recoil of the heavy DM state neglected at O(delta/m_chi)):

    omega + delta = q.v - q^2 / (2 m_chi)   =>   |v| >= v_min(q, omega) = | (omega + delta)/q + q/(2 m_chi) |

delta > 0: endothermic (up-scattering, chi1 -> chi2). delta < 0: exothermic (down-scattering, chi2 -> chi1; the halo must contain
the excited state). delta = 0: elastic (the standard case).

Differential rate per target mass (Hochberg et al. PRL 127 (2021) 151802; Knapen, Kozaczuk & Lin PRD 104 (2021) 015031, Eq. 4,
written with the reference cross section sigma_e-bar of Essig, Mardon & Volansky PRD 85 (2012) 076007):

    dR/domega = f rho_chi sigma_e / (m_chi rho_T mu_chie^2 8 pi^2 alpha)  Integral dq q^3 |F_med(q)|^2  W(q, omega)  eta(v_min)

    W(q, omega) = Im[-1/eps(q, omega)]   (loss function: the interacting, screened density response of the electrons)
    F_med(q)    = (q0^2 + m_med^2) / (q^2 + m_med^2),  q0 = alpha m_e   (=1 heavy mediator, (q0/q)^2 ultralight)
    eta(v_min)  = Integral d^3v f(v)/v Theta(v - v_min)    (Standard Halo Model, CCDarkSens parameters by default)

The loss function multiplies any spin-independent coupling to the electron *number density* (vector or scalar mediator, in the
non-relativistic limit), because Im[-1/eps] q^2/(4 pi alpha) is the density-density response of the interacting electrons
(Knapen, Kozaczuk & Lin 2021 Sec. II; for a scalar mediator see Gelmini, Takhistov & Vitagliano PLB 809 (2020) 135779). The
in-medium mixing of a *dark photon* with the photon is what makes the screening identical to the photon's; a scalar that does
not mix sees the same density response (the screening comes from the electron-electron Coulomb interaction, not from the
mediator). With delta = 0 and F_med = 1 or (q0/q)^2 this is identical to dmtargets.rates.scatter_rate_per_sigma and to
millicharge.mcp.rates.dRdomega (tests/test_ldm.py checks both).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
for p in (os.path.join(REPO, 'millicharge'), os.path.join(REPO, 'src')):
    if p not in sys.path:
        sys.path.insert(0, p)

from mcp.rates import load_response, response_from_arrays, eta_shm, halo_c, ELFTable   # noqa: E402,F401
from mcp.constants import (ALPHA, ME, HBARC_EV_A, HBARC_EV_CM, C_CM_S, CM, GRAM, KG, YEAR, AMU,      # noqa: E402,F401
                           RHO_DM_GEV_CM3, HALO_SHM)
from dmtargets.paths import expand as dmt_expand, CCDARKSENS_ROOT   # noqa: E402,F401

Q0 = ALPHA * ME                                  # 3.73 keV: reference momentum of sigma_e-bar
SIGMA_REF = 1.0                                  # rates are computed per sigma_e-bar = 1 cm^2 and scale linearly
# Si loss-function package. $LDM_SI_RESPONSE overrides; otherwise the first existing of the work-area copy and the repository copy
# (data/dmchain is where scripts/install.sh and the dmchain pipeline leave it on Saturn).
_SI_REL = os.path.join('dmchain', 'Si', 'darkelf_recipe', 'Si_darkelf_recipe_lq.mrp.h5')
_SI_CANDIDATES = [dmt_expand(os.path.join('~/work', _SI_REL)), os.path.join(REPO, 'data', _SI_REL)]
SI_RESPONSE = os.environ.get('LDM_SI_RESPONSE') or next((p for p in _SI_CANDIDATES if os.path.exists(p)), _SI_CANDIDATES[0])


def si_response(response='screened'):
    """Option 'package': the dmchain Si package (DarkELF recipe: GPAW RPA with local fields to 5 1/A + impulse-approximation tail with a
    step at each binding energy). Not the default since 2026-12-06: its tail overestimates the near-gap, large-q response (finding F1)."""
    return load_response(dmt_expand(SI_RESPONSE), response)


def qcdark2_response(path=None):
    """Independent Si loss function: QCDark2 (Dreyer, Essig, Fernandez-Serra, Hott & Singal, arXiv:2603.12326; CC0), all-electron
    Gaussian-basis RPA, LFE up to q_LFE, q = 0.01-25 alpha m_e, omega = 0-50 eV (data/ext/Si_comp.h5, scripts/fetch_ext_data.sh).
    E_gap = first energy with response at any q (indirect transitions open at finite q)."""
    import h5py
    path = path or os.path.join(HERE, '..', 'data', 'ext', 'Si_comp.h5')
    with h5py.File(path, 'r') as f:
        E, q, eps = f['E'][()], f['q'][()], f['epsilon'][()]
    elf = np.nan_to_num(np.imag(-1.0 / eps))
    elf[elf < 0] = 0.0
    on = (elf > 1e-6 * elf.max()).any(axis=0)
    return response_from_arrays(q * ALPHA * ME / HBARC_EV_A, E, elf, float(E[np.argmax(on)]), 2.329, material='Si_QCDark2')


ONSET_CALIBRATED = (5.65, 2.5)    # (Delta [eV], n): src/analysis/large_q_onset_calibration.py (QCDark2 Si/Ge/GaAs)


def package_response(onset=ONSET_CALIBRATED, response='screened'):
    """Option 'package_onset': the GPAW part of the Si package (q <= 4.975 1/A) with the impulse-approximation tail re-attached using the
    final-state onset g(omega - E_b) of dmtargets.large_q (onset=None reproduces the 'package' option). Cached in data/ext."""
    if onset is None:
        return si_response(response)
    tag = f'{onset[0]:g}_{onset[1]:g}'
    out = os.path.join(HERE, '..', 'data', 'ext', f'Si_package_onset_{tag}.mrp.h5')
    if not os.path.exists(out):
        from dmtargets.material_response import MaterialResponse
        from dmtargets.large_q import extend_large_q
        base = MaterialResponse.load(dmt_expand(SI_RESPONSE).replace('_lq.mrp.h5', '.mrp.h5'))
        extend_large_q(base, q_max_invA=50.0, binding_eV='measured', onset=tuple(onset)).save(out)
    return load_response(out, response)


def default_response():
    """The Si loss function used for every result unless a configuration says otherwise: QCDark2 (all-electron RPA)."""
    return qcdark2_response()


RESPONSES = {'default': default_response, 'qcdark2': qcdark2_response, 'package': si_response, 'package_onset': package_response}


def reduced_mass(a, b):
    return a * b / (a + b)


def F_med(q, m_med_eV):
    """Mediator form factor normalised to 1 at q = q0. m_med_eV = np.inf: contact (heavy); 0: ultralight (q0/q)^2."""
    q = np.asarray(q, float)
    if np.isinf(m_med_eV):
        return np.ones_like(q)
    return (Q0 ** 2 + m_med_eV ** 2) / (q ** 2 + m_med_eV ** 2)


def vmin_inel(q, omega, m_chi_eV, delta_eV=0.0):
    """|v_min| for inelastic scattering (units of c)."""
    return np.abs((omega + delta_eV) / q + q / (2.0 * m_chi_eV))


def q_window(omega, m_chi_eV, delta_eV, vmax):
    """Range of q for which |(omega + delta)/q + q/2m| <= vmax (None if empty). Solves q^2/2m -/+ q vmax + (omega+delta) = 0."""
    e = omega + delta_eV
    a = m_chi_eV * vmax
    disc = a * a - 2.0 * m_chi_eV * e
    if disc < 0:
        return None
    hi = a + np.sqrt(disc)
    lo = a - np.sqrt(disc)                        # >0 for e>0; <=0 for e<=0
    if e <= 0:                                    # the other branch: q^2/2m + q vmax + e = 0 -> lower root
        lo = -a + np.sqrt(a * a - 2.0 * m_chi_eV * e)
    return max(lo, 1e-3), hi


def omega_range(m_chi_eV, delta_eV, vmax):
    """Kinematically allowed deposits: 0 < omega <= m_chi vmax^2 / 2 - delta."""
    return 0.0, 0.5 * m_chi_eV * vmax ** 2 - delta_eV


def dRdomega(resp, omega_eV, m_chi_eV, sigma_e_cm2=1.0, m_med_eV=np.inf, delta_eV=0.0, f=1.0, halo=None, nq=600,
             rho_gev_cm3=RHO_DM_GEV_CM3, extra_q_weight=None):
    """dR/domega [events / kg / year / eV] at the energies omega_eV.

    sigma_e_cm2: reference cross section sigma_e-bar (at q = q0 = alpha m_e); m_med_eV: mediator mass (np.inf: heavy, 0: light);
    delta_eV: mass splitting m_out - m_in (inelastic); f: fraction of the local DM density in the incoming state;
    extra_q_weight(q): optional extra |F(q)|^2-like weight (e.g. dipole couplings), default 1."""
    v0, vE, vesc = halo_c(halo)
    vmax = vE + vesc
    tab = resp['table']
    mu = reduced_mass(m_chi_eV, ME)
    rho_chi = f * rho_gev_cm3 * 1e9 / CM ** 3                                    # eV^4
    rho_T = resp['density_g_cm3'] * GRAM / CM ** 3                               # eV^4
    pref = rho_chi * sigma_e_cm2 * CM ** 2 / (m_chi_eV * rho_T * mu ** 2 * 8 * np.pi ** 2 * ALPHA)
    omega = np.atleast_1d(np.asarray(omega_eV, float))
    out = np.zeros_like(omega)
    wtop = omega_range(m_chi_eV, delta_eV, vmax)[1]
    for i, w in enumerate(omega):
        if w <= 0 or w >= wtop:
            continue
        win = q_window(w, m_chi_eV, delta_eV, vmax)
        if win is None or win[1] <= win[0]:
            continue
        q = np.geomspace(win[0], win[1], nq)
        integrand = q ** 4 * F_med(q, m_med_eV) ** 2 * tab(q, np.full_like(q, w)) * eta_shm(vmin_inel(q, w, m_chi_eV, delta_eV),
                                                                                         v0, vE, vesc)
        if extra_q_weight is not None:
            integrand = integrand * extra_q_weight(q)
        out[i] = pref * np.trapezoid(integrand, np.log(q))                      # dq q^3 = d(ln q) q^4
    return out * KG * YEAR


def energy_grid(resp, m_chi_eV, delta_eV=0.0, dE=0.01, Emax=50.0, halo=None):
    v0, vE, vesc = halo_c(halo)
    top = min(resp['omega_max_eV'], omega_range(m_chi_eV, delta_eV, vE + vesc)[1], Emax)
    Eg = resp['E_gap_eV']
    return np.arange(Eg, top + 0.5 * dE, dE) if top > Eg else np.array([])


def spectrum(resp, m_chi_eV, dE=0.01, Emax=50.0, **kw):
    """(E, dR/dE) on the energy grid gap .. kinematic end (events/kg/yr/eV)."""
    E = energy_grid(resp, m_chi_eV, kw.get('delta_eV', 0.0), dE, Emax, kw.get('halo'))
    return E, (dRdomega(resp, E, m_chi_eV, **kw) if len(E) else np.zeros(0))


# --------------------------------------------------------------------------------------------------------------------------
# A transparent "ideal counting" limit (no backgrounds): n_e from a simple pair-creation model, a threshold in n_e, Poisson 90%.
# The CCDarkSens profile-likelihood chain (ldm.ccdarksens) is the production path; this one is for fast scans and cross-checks.
# --------------------------------------------------------------------------------------------------------------------------
EPS_EH_SI = 3.8          # mean energy per e-h pair in Si at low energy (eV); Ramanathan & Kurinsky 2020 give 3.6-3.8
EG_SI = 1.12


def n_e_simple(E, Eg=EG_SI, eps=EPS_EH_SI):
    """Step model n_e = 1 + floor((E - Eg)/eps) (Essig et al. 2016): the reference 'simple' ionization model."""
    E = np.asarray(E, float)
    return np.where(E >= Eg, 1 + np.floor((E - Eg) / eps), 0).astype(int)


def counts_above(E, dRdE, ne_min=2, exposure_kg_yr=1.0, Eg=EG_SI, eps=EPS_EH_SI):
    if len(E) < 2:
        return 0.0
    w = (n_e_simple(E, Eg, eps) >= ne_min).astype(float)
    return float(np.trapezoid(dRdE * w, E)) * exposure_kg_yr


def poisson_ul(n_obs=0, cl=0.9):
    """Classical Poisson upper limit on the signal mean with no background (n_obs = 0: 2.303 at 90% CL)."""
    from scipy.optimize import brentq
    from scipy.stats import poisson
    return brentq(lambda mu: poisson.cdf(n_obs, mu) - (1 - cl), 1e-6, 100 + 10 * n_obs)
