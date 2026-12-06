"""Inelastic (pseudo-Dirac) light dark matter with a dark-photon mediator: endothermic and exothermic electron scattering in Si.

Model (Tucker-Smith & Weiner 2001; light iDM: Izaguirre, Krnjaic, Schuster & Toro 2015-2017). A Dirac fermion charged under a
dark U(1) gets a small Majorana mass that splits it into two Majorana states chi1 (m_chi) and chi2 (m_chi + delta). The dark
photon (mass m_A', kinetic mixing eps, dark coupling g_D = sqrt(4 pi alpha_D)) couples them *off-diagonally*:

    L  >  i g_D A'_mu  chi2-bar gamma^mu chi1  +  eps e A'_mu J^mu_EM

so every scattering changes the DM state:
  * up-scattering   chi1 e -> chi2 e   (endothermic, delta > 0): costs delta, kills the light masses (needs m v^2/2 > delta)
  * down-scattering chi2 e -> chi1 e   (exothermic, delta < 0 in core's convention): releases |delta|, which goes into the electron.

The non-relativistic matrix element is the same as elastic dark-photon exchange, so the reference cross section is the standard
    sigma_e-bar = 16 pi alpha alpha_D eps^2 mu_chie^2 / (m_A'^2 + (alpha m_e)^2)^2        (Essig, Mardon & Volansky 2012)
and the rate is core.dRdomega with delta != 0 and f = the fraction of the local DM in the incoming state:
    endothermic: f = 1 - f2 ~ 1;   exothermic: f = f2 (cosmological excited fraction, model dependent; quoted as f2 * sigma_e).

Exothermic signal in a CCD: the electron receives omega ~ |delta| +- q v, a line broadened by the DM velocity. Because the energy
comes from the mass splitting, not the kinetic energy, there is no minimum DM mass: a 10 keV DM particle with |delta| = 10 eV
still deposits ~10 eV (3 electrons in Si). The line position measures delta, its width sqrt(...)~ q v measures m_chi.
"""
import numpy as np

from . import core
from .core import ALPHA, ME, Q0, reduced_mass, CM


def sigma_e_dark_photon(eps, alpha_D, m_Ap_eV, m_chi_eV):
    """Reference DM-electron cross section [cm^2] for dark-photon exchange (elastic or inelastic)."""
    mu = reduced_mass(m_chi_eV, ME)
    return 16 * np.pi * ALPHA * alpha_D * eps ** 2 * mu ** 2 / (m_Ap_eV ** 2 + Q0 ** 2) ** 2 / CM ** 2


def y_from_sigma(sigma_e_cm2, m_chi_eV, m_Ap_eV, alpha_D=0.5):
    """Dimensionless thermal-target variable y = eps^2 alpha_D (m_chi/m_A')^4 from sigma_e-bar (heavy mediator, m_A' >> q0)."""
    mu = reduced_mass(m_chi_eV, ME)
    eps2 = sigma_e_cm2 * CM ** 2 * (m_Ap_eV ** 2 + Q0 ** 2) ** 2 / (16 * np.pi * ALPHA * alpha_D * mu ** 2)
    return eps2 * alpha_D * (m_chi_eV / m_Ap_eV) ** 4


def spectrum(resp, m_chi_eV, delta_eV, sigma_e_cm2=1.0, f_in=1.0, m_med_eV=np.inf, dE=0.01, Emax=50.0, halo=None, nq=800):
    """(E, dR/dE) [events/kg/yr/eV] for chi_in e -> chi_out e with m_out - m_in = delta_eV (negative: exothermic)."""
    return core.spectrum(resp, m_chi_eV, dE=dE, Emax=Emax, sigma_e_cm2=sigma_e_cm2, m_med_eV=m_med_eV, delta_eV=delta_eV,
                         f=f_in, halo=halo, nq=nq)


def endothermic_mass_threshold(delta_eV, E_th_eV=1.12, halo=None):
    """Lightest chi1 that can deposit E_th while up-scattering: m v_max^2/2 >= delta + E_th."""
    v0, vE, vesc = core.halo_c(halo)
    return 2 * (delta_eV + E_th_eV) / (vE + vesc) ** 2


def line_width(m_chi_eV, delta_eV, halo=None):
    """Rough width of the exothermic line: q v with q ~ sqrt(2 m |delta|) ... bounded by m v^2 (both in eV): diagnostic only."""
    v0, vE, vesc = core.halo_c(halo)
    v = vE
    return min(np.sqrt(2 * m_chi_eV * abs(delta_eV)) * v * 2, m_chi_eV * v * v) if delta_eV < 0 else np.nan


def ideal_limit(resp, masses_eV, delta_eV, ne_min=2, exposure_kg_yr=1.0, m_med_eV=np.inf, n_ul=None):
    """Background-free 90% CL limit on f_in * sigma_e-bar [cm^2] above an n_e threshold (simple step ionization model)."""
    n_ul = n_ul or core.poisson_ul(0)
    out = []
    for m in masses_eV:
        E, R = spectrum(resp, m, delta_eV, 1.0, 1.0, m_med_eV)
        c = core.counts_above(E, R, ne_min, exposure_kg_yr)
        out.append(n_ul / c if c > 0 else np.inf)
    return np.array(out)
