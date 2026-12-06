"""SIMP / ELDER / strongly-interacting light DM with a dark-photon portal: predicted sigma_e-bar bands and what a Si CCD tests.

SIMP (Hochberg, Kuflik, Volansky & Wacker, PRL 113 (2014) 171301, arXiv:1402.5143): the relic density is set by 3 -> 2
self-annihilation inside the dark sector, m ~ alpha_eff (T_eq^2 M_Pl)^(1/3) ~ MeV-GeV. The 3 -> 2 process heats the dark
sector, so it must stay in *kinetic* equilibrium with the SM (here: through a dark photon) while 2 -> 2 annihilation to the SM
stays subdominant. That brackets the portal coupling (1402.5143 Eqs. 18-19) and therefore the electron cross section:

    sigma_e-bar = 16 pi alpha mu_chie^2 y / m_chi^4,     y = eps^2 alpha_D (m_chi/m_A')^4         (ELDER 1706.05381 Eq. 3.7)

  * upper edge  y_WIMP: the portal alone would set the relic density (complex-scalar freeze-out, ELDER Eq. 3.6)
        y_WIMP ~ 1.4e-11 xi^-2 (Omega h^2/0.1)^-1 (m/10 MeV)^2 (x_f/20)^2,  xi = 1 - 4 m^2/m_A'^2
  * lower edge  y_ELDER: the coupling at which the DM decouples *elastically* from the SM (ELDER: Kuflik, Perelstein,
        Rey-Le Lorier & Tsai, PRL 116 (2016) 221302, arXiv:1512.04545; JHEP 08 (2017) 078, arXiv:1706.05381). Below it the
        dark sector cannot dump the 3->2 heat. We use the numerical line of 1706.05381 Fig. 3 (read off; Eq. 3.5 with x_d = 17
        lands 14-30x lower than the plotted line, see docs/lit/simp_elder.md Sec. 3.2).

Detection: the mediator is a dark photon with m_A' ~ (2-3) m_chi >> alpha m_e, i.e. the standard *heavy-mediator* DM-electron
rate (core.dRdomega, F_med = 1). So a SIMP/ELDER limit is the elastic heavy-mediator limit compared with this band; the large-
sigma end is closed by the overburden (overburden.sigma_ceiling).
"""
import numpy as np

from .core import ALPHA, ME, CM, reduced_mass

# ELDER line read off 1706.05381 Fig. 3 (m_chi [MeV], sigma_e [cm^2]); coarse, +-30% in sigma
ELDER_FIG3 = np.array([[3.0, 5e-39], [10.0, 3e-40], [30.0, 1e-41], [100.0, 6e-43], [260.0, 1e-44]])


def sigma_from_y(y, m_chi_eV):
    mu = reduced_mass(m_chi_eV, ME)
    return 16 * np.pi * ALPHA * mu ** 2 * y / m_chi_eV ** 4 / CM ** 2


def y_from_sigma(sig_cm2, m_chi_eV):
    return sig_cm2 / sigma_from_y(1.0, m_chi_eV)


def y_wimp(m_chi_eV, mA_over_m=3.0, omega_h2=0.12, x_f=20.0):
    xi = 1 - 4 / mA_over_m ** 2
    return 1.4e-11 / xi ** 2 * (omega_h2 / 0.1) ** -1 * (m_chi_eV / 10e6) ** 2 * (x_f / 20.0) ** 2


def sigma_wimp(m_chi_eV, **kw):
    """Upper edge of the SIMP band: complex-scalar thermal freeze-out target (cm^2)."""
    return sigma_from_y(y_wimp(m_chi_eV, **kw), m_chi_eV)


def sigma_elder(m_chi_eV):
    """Lower edge: ELDER line (cm^2), log-log interpolation of 1706.05381 Fig. 3; NaN outside 3-260 MeV."""
    m = np.atleast_1d(np.asarray(m_chi_eV, float)) / 1e6
    x, y = np.log(ELDER_FIG3[:, 0]), np.log(ELDER_FIG3[:, 1])
    out = np.exp(np.interp(np.log(m), x, y))
    out[(m < ELDER_FIG3[0, 0]) | (m > ELDER_FIG3[-1, 0])] = np.nan
    return out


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
