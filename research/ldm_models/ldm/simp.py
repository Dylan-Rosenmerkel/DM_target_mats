"""SIMP / ELDER / strongly-interacting light DM with a dark-photon portal: predicted sigma_e-bar bands and what a Si CCD tests.

SIMP (Hochberg, Kuflik, Volansky & Wacker, PRL 113 (2014) 171301, arXiv:1402.5143): the relic density is set by 3 -> 2
self-annihilation inside the dark sector, m ~ alpha_eff (T_eq^2 M_Pl)^(1/3) ~ MeV-GeV. The 3 -> 2 process heats the dark
sector, so it must stay in *kinetic* equilibrium with the SM (here: through a dark photon) while 2 -> 2 annihilation to the SM
stays subdominant. That brackets the portal coupling (1402.5143 Eqs. 18-19) and therefore the electron cross section:

    sigma_e-bar = 16 pi alpha mu_chie^2 y / m_chi^4,     y = eps^2 alpha_D (m_chi/m_A')^4         (ELDER 1706.05381 Eq. 3.7)

  * upper edge  y_WIMP: the portal alone would set the relic density (complex-scalar freeze-out, 1706.05381 Eq. 3.6)
        y_WIMP / xi^2 ~ 1.4e-11 (Omega h^2/0.1)^-1 (m/10 MeV)^2 (x_f/20)^2,  xi = 1 - 4 m^2/m_A'^2
        (sigma v ~ y / xi^2 near the s-channel pole, so a fixed relic density needs y ~ xi^2; before the 2026-12-06 audit the code
        divided by xi^2, a factor xi^-4 = 10.5 too high for m_A' = 3 m). The line plotted in 1706.05381 Fig. 3 corresponds to
        xi -> 1 (m_A' >> 2m) with the full numerical freeze-out; it is the default upper edge (data/kuflik1706_fig3_WIMP.csv).
  * lower edge  y_ELDER: the coupling at which the DM decouples *elastically* from the SM (ELDER: Kuflik, Perelstein,
        Rey-Le Lorier & Tsai, PRL 116 (2016) 221302, arXiv:1512.04545; JHEP 08 (2017) 078, arXiv:1706.05381). Below it the
        dark sector cannot dump the 3->2 heat. We use the numerical line of 1706.05381 Fig. 3 (digitised from the vector PDF,
        data/kuflik1706_fig3_ELDER.csv; Eq. 3.5 with x_d = 17 lands 14-30x lower than the plotted line, docs/lit/simp_elder.md Sec. 3.2).

Detection: the DM is a complex scalar charged under U(1)_D (1706.05381 Sec. 3.1, all of it couples), and the dark photon has
m_A' > 2 m_chi >~ 2 MeV, far above the momentum transfer of DM-electron scattering (q <~ 10 keV): a contact interaction, F_med = 1.
Non-relativistically the DM spin does not enter. The SIMP/ELDER electron signal is therefore exactly the standard heavy-mediator
DM-electron rate (core.dRdomega), and any heavy-mediator sigma_e-bar limit (ours, DAMIC-M's, SENSEI's) is a limit on this model;
1706.05381 Fig. 3 itself overlays XENON10 and semiconductor projections. The large-sigma end is closed by the overburden.

Convention: 1706.05381 Eq. 30 writes sigma_e^DD = 16 pi alpha m_e^2 y / m_chi^4 (m_e^2 where sigma_e-bar has mu_chie^2). The
digitised lines are converted to sigma_e-bar by (mu_chie/m_e)^2 (0.73 at 3 MeV, 0.90 at 10 MeV, 0.99 at 100 MeV).
"""
import os

import numpy as np

from .core import ALPHA, ME, CM, reduced_mass

_DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
# ELDER and WIMP lines of 1706.05381 Fig. 3 (m_chi [MeV], sigma_e [cm^2]), digitised from the vector PDF (audit 2026-12-06, P8)
ELDER_FIG3 = np.loadtxt(os.path.join(_DATA, 'kuflik1706_fig3_ELDER.csv'), delimiter=',')
WIMP_FIG3 = np.loadtxt(os.path.join(_DATA, 'kuflik1706_fig3_WIMP.csv'), delimiter=',')


def sigma_from_y(y, m_chi_eV):
    mu = reduced_mass(m_chi_eV, ME)
    return 16 * np.pi * ALPHA * mu ** 2 * y / m_chi_eV ** 4 / CM ** 2


def y_from_sigma(sig_cm2, m_chi_eV):
    return sig_cm2 / sigma_from_y(1.0, m_chi_eV)


def y_wimp(m_chi_eV, mA_over_m=np.inf, omega_h2=0.12, x_f=20.0):
    """Thermal (freeze-out) target, 1706.05381 Eq. 3.6: y = 1.4e-11 xi^2 (...), xi = 1 - 4 m^2/m_A'^2 (-> 1 for a heavy A')."""
    xi = 1 - 4 / mA_over_m ** 2
    return 1.4e-11 * xi ** 2 * (omega_h2 / 0.1) ** -1 * (m_chi_eV / 10e6) ** 2 * (x_f / 20.0) ** 2


def _loglog(tab, m_chi_eV):
    m = np.atleast_1d(np.asarray(m_chi_eV, float)) / 1e6
    out = np.exp(np.interp(np.log(m), np.log(tab[:, 0]), np.log(tab[:, 1])))
    out[(m < tab[0, 0]) | (m > tab[-1, 0])] = np.nan
    return out


def kuflik_to_sigmabar(m_chi_eV):
    """sigma_e-bar / sigma_e^DD(1706.05381 Eq. 30) = (mu_chie/m_e)^2 at equal y."""
    m = np.asarray(m_chi_eV, float)
    return (reduced_mass(m, ME) / ME) ** 2


def sigma_wimp(m_chi_eV, mA_over_m=None, **kw):
    """Upper edge of the SIMP band (sigma_e-bar, cm^2). Default: the WIMP line of 1706.05381 Fig. 3 (numerical, m_A' >> 2m), 1 MeV - 1 GeV.
    mA_over_m given: the analytic Eq. 3.6 with xi = 1 - 4/(m_A'/m)^2."""
    if mA_over_m is None and not kw:
        return _loglog(WIMP_FIG3, m_chi_eV) * kuflik_to_sigmabar(m_chi_eV)
    return sigma_from_y(y_wimp(m_chi_eV, np.inf if mA_over_m is None else mA_over_m, **kw), m_chi_eV)


def sigma_elder(m_chi_eV):
    """Lower edge: ELDER line (cm^2), log-log interpolation of 1706.05381 Fig. 3; NaN outside the plotted range."""
    return _loglog(ELDER_FIG3, m_chi_eV) * kuflik_to_sigmabar(m_chi_eV)


def eps_window(alpha_eff=1.0, T_eq_eV=0.8, M_pl_eV=1.22e28):
    """SIMP kinetic-mixing window (1402.5143 Eqs. 18-19): eps_min ~ 2 alpha^1/2 (T/M)^1/3, eps_max ~ 0.1 alpha (T/M)^1/6.
    T_eq ~ 0.8 eV (matter-radiation equality)."""
    r = T_eq_eV / M_pl_eV
    return 2 * alpha_eff ** 0.5 * r ** (1 / 3), 0.1 * alpha_eff * r ** (1 / 6)


def band_coverage(m_MeV, sigma_ul):
    """Fraction (in log sigma) of the SIMP band [ELDER, WIMP] excluded by an upper limit at each mass (0..1, NaN if no band)."""
    m = np.asarray(m_MeV, float) * 1e6
    lo, hi = np.log(sigma_elder(m)), np.log(sigma_wimp(m))
    ul = np.log(np.asarray(sigma_ul, float))
    return np.clip((hi - ul) / (hi - lo), 0, 1)
