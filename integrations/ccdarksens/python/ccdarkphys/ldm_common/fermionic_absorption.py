"""Fermionic absorption DM in Si: chi + e -> nu + e (Dror, Elor, McGehee & Yu, PRD 103 (2021) 035001, arXiv:2011.01940).

Operator (vector, 2011.01940 Eq. 19):  O_V = (1/Lambda^2) (chi-bar gamma^mu P_R nu)(e-bar gamma_mu e),  sigma_e = m_chi^2/(4 pi Lambda^4).
The DM (at rest) converts its rest mass into a neutrino: the neutrino carries momentum q = E_nu = m_chi - omega, so the
momentum transfer to the electrons is fixed by the energy deposit (a *line* in the (q, omega) plane, not a velocity-integrated
region). The rate does not depend on the halo velocity distribution.

Loss-function form (derived here; docs/lit/other_models.md Sec. 2 sketches it). For non-relativistic electrons, e-bar gamma_mu e
reduces to the electron density, so the electronic side is the dynamic structure factor S(q, omega) = q^2/(2 pi alpha) Im[-1/eps]
(fluctuation-dissipation at T = 0, the same normalisation that turns Fermi's golden rule into core.dRdomega). The lepton trace,
averaged over the DM spin, gives |M|^2/(2E_nu 2m_chi) = 1/4 for chi at rest, so

    Gamma = (1/4 Lambda^4) Int d^3p_nu/(2pi)^3 S(p_nu, m_chi - E_nu)
    dGamma/domega = q^2 S(q, omega)/(8 pi^2 Lambda^4) = sigma_e q^4 Im[-1/eps(q, omega)] / (4 pi^2 alpha m_chi^2),  q = m_chi - omega
    dR/domega = rho_chi/(m_chi rho_T) dGamma/domega

Check (tests): for free electrons at rest, Im[-1/eps] = (4 pi^2 alpha n_e/q^2) delta(omega - q^2/2m_e), this gives
Gamma = n_e sigma_e / (1 + q/m_e) -> n_e sigma_e for m_chi << m_e, i.e. sigma_e is the free-electron absorption cross section
(times v) of Dror et al. Only the vector operator is implemented (the axial one couples to the electron spin: Im eps-like
response, not the loss function).

Signal: for m_chi >> binding energies the deposit sits near the Bethe ridge omega ~ m_chi^2/(2 m_e): m_chi = 3 keV -> ~9 eV,
5 keV -> ~25 eV, 7 keV -> ~48 eV. Our loss-function table stops at omega = 60 eV, so the CCD window (<= 50 eV) covers
m_chi ~ 1.5-7 keV; for heavier DM the spectrum is truncated (conservative). In Si the line q = m_chi - omega crosses the plasmon
for m_chi <~ 5 keV, pulling the deposit to 17-23 eV. Germanium has been searched at these masses (CDEX-10, arXiv:2404.09793,
0.1-10 keV); xenon (PandaX-4T, arXiv:2206.02339) covers 10-180 keV. Cosmology: at ~1 keV the leading constraint is
overproduction (Lambda above the weak scale); chi -> nu 3 gamma scales as m^13 (2011.01940 Sec. III).
"""
import numpy as np

from .core import ALPHA, CM, GRAM, KG, YEAR, RHO_DM_GEV_CM3


def dRdomega(resp, omega_eV, m_chi_eV, sigma_e_cm2=1.0):
    """[events/kg/yr/eV] for the vector operator, reference cross section sigma_e = m^2/(4 pi Lambda^4)."""
    w = np.atleast_1d(np.asarray(omega_eV, float))
    q = m_chi_eV - w
    ok = (q > 0) & (w > 0)
    W = np.zeros_like(w)
    W[ok] = resp['table'](q[ok], w[ok])
    rho = RHO_DM_GEV_CM3 * 1e9 / CM ** 3
    rho_T = resp['density_g_cm3'] * GRAM / CM ** 3
    dG = sigma_e_cm2 * CM ** 2 * np.where(ok, q, 0.0) ** 4 * W / (4 * np.pi ** 2 * ALPHA * m_chi_eV ** 2)
    return rho / (m_chi_eV * rho_T) * dG * KG * YEAR


def spectrum(resp, m_chi_eV, sigma_e_cm2=1.0, dE=0.01, Emax=50.0):
    top = min(Emax, m_chi_eV, resp['omega_max_eV'])
    Eg = resp['E_gap_eV']
    if top <= Eg:
        return np.array([]), np.array([])
    E = np.arange(Eg, top + 0.5 * dE, dE)
    return E, dRdomega(resp, E, m_chi_eV, sigma_e_cm2)


def lambda_from_sigma(sigma_e_cm2, m_chi_eV):
    """Operator scale Lambda [eV] from sigma_e = m^2/(4 pi Lambda^4)."""
    return (m_chi_eV ** 2 / (4 * np.pi * np.asarray(sigma_e_cm2) * CM ** 2)) ** 0.25
