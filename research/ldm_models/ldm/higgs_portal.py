"""Higgs-portal light dark matter in silicon: a scalar mediator phi that mixes with the Higgs boson.

Model (Krnjaic, PRD 94 (2016) 073009, arXiv:1512.04119; Knapen, Lin & Zurek, PRD 96 (2017) 115021, arXiv:1709.07882, Sec. on
scalar mediators). After electroweak symmetry breaking, phi mixes with h with angle theta and inherits the Higgs couplings:

    L  >  - g_chi phi chi-bar chi  -  sin(theta) phi  sum_f (m_f / v) f-bar f  -  sin(theta) phi (f_N m_N / v) N-bar N

v = 246.22 GeV. The coupling to a nucleon N comes from the quark Yukawas and the gluon (trace-anomaly) term: f_N ~ 0.3
(f_N = 2/9 + 7/9 sum_q f_Tq; see the lit notes docs/lit/higgs_portal.md for the value and its uncertainty). Because the coupling
is proportional to mass, the electron coupling is suppressed relative to the nucleon one by

    y_e / g_N = m_e / (f_N m_N) ~ 1.8e-3      =>  sigma_e / sigma_n ~ 3e-6 (mu_e/mu_n)^2

so in the Higgs portal **nuclear channels dominate** in a Si detector: nuclear recoils above ~0.5 GeV, and below that the
**Migdal effect** (an electronic excitation shaken off by the recoiling nucleus), which reaches lower masses because the electronic
energy, not the quenched recoil, is detected. DM-electron scattering is included for completeness and for the "electrophilic"
variant (a scalar coupled only to leptons), where it is the leading channel.

Reference cross sections (Dirac/Majorana-fermion chi, non-relativistic, spin-independent):
    sigma_e-bar = g_chi^2 y_e^2 sin^2(theta) mu_e^2 / (pi (m_phi^2 + q0^2)^2),   q0 = alpha m_e,  y_e = m_e/v
    sigma_n     = g_chi^2 g_N^2 sin^2(theta) mu_n^2 / (pi m_phi^4),              g_N = f_N m_N / v   (at q = 0)
Coherent nuclear cross section: sigma_A = sigma_n A^2 (mu_A/mu_n)^2 |F_med(q)|^2 (the scalar couples equally to p and n).
"""
import numpy as np

from . import core
from .core import ALPHA, ME, AMU, CM, GRAM, KG, YEAR, Q0, RHO_DM_GEV_CM3, reduced_mass

V_HIGGS = 246.22e9            # eV
M_NUCLEON = 938.92e6          # eV (average of p and n)
F_N = 0.30                    # nucleon Higgs coupling factor (docs/lit/higgs_portal.md); uncertainty ~ +-0.03
Y_E = ME / V_HIGGS            # electron Yukawa, 2.08e-6
SI = dict(Z=14, A=28.0855, m_N=28.0855 * AMU)


# ------------------------------------------------------------------------------------------------------------------- couplings
def g_N(f_N=F_N):
    return f_N * M_NUCLEON / V_HIGGS


def sigma_e(gchi_sin, m_chi_eV, m_phi_eV):
    """sigma_e-bar [cm^2] for the product gchi_sin = g_chi sin(theta)."""
    mu = reduced_mass(m_chi_eV, ME)
    return gchi_sin ** 2 * Y_E ** 2 * mu ** 2 / (np.pi * (m_phi_eV ** 2 + Q0 ** 2) ** 2) / CM ** 2


def sigma_n(gchi_sin, m_chi_eV, m_phi_eV, f_N=F_N):
    """sigma_n [cm^2] at zero momentum transfer for gchi_sin = g_chi sin(theta)."""
    mu = reduced_mass(m_chi_eV, M_NUCLEON)
    return gchi_sin ** 2 * g_N(f_N) ** 2 * mu ** 2 / (np.pi * m_phi_eV ** 4) / CM ** 2


def sigma_e_over_sigma_n(m_chi_eV, m_phi_eV, f_N=F_N):
    """Fixed ratio of the two reference cross sections in the Higgs portal (independent of the couplings)."""
    return sigma_e(1.0, m_chi_eV, m_phi_eV) / sigma_n(1.0, m_chi_eV, m_phi_eV, f_N)


def gchi_sin_from_sigma_n(sig_n_cm2, m_chi_eV, m_phi_eV, f_N=F_N):
    return np.sqrt(sig_n_cm2 / sigma_n(1.0, m_chi_eV, m_phi_eV, f_N))


def F_med_nuclear(q, m_phi_eV):
    """Propagator normalised at q = 0: m_phi^2/(q^2 + m_phi^2) (1 for a heavy mediator)."""
    return 1.0 if np.isinf(m_phi_eV) else m_phi_eV ** 2 / (np.asarray(q) ** 2 + m_phi_eV ** 2)


# ------------------------------------------------------------------------------------------------------------- nuclear recoils
def lindhard_quenching(E_R_eV, Z=14, A=28.0855, k=None):
    """Lindhard ionization efficiency Q(E_R) (electron-equivalent / recoil energy). Si: k = 0.133 Z^(2/3) A^(-1/2) = 0.146.
    Measured Si quenching below ~1 keVnr (Chavarria et al. PRD 94 (2016) 082007; Izraelevitch et al. 2017) falls below Lindhard;
    treat sub-keV nuclear-recoil limits as optimistic."""
    k = 0.133 * Z ** (2 / 3) * A ** (-0.5) if k is None else k
    eps = 11.5 * (np.asarray(E_R_eV) / 1e3) * Z ** (-7 / 3)
    g = 3 * eps ** 0.15 + 0.7 * eps ** 0.6 + eps
    return k * g / (1 + k * g)


def dRdER(E_R_eV, m_chi_eV, sig_n_cm2=1.0, m_phi_eV=np.inf, target=SI, halo=None):
    """Nuclear-recoil spectrum [events/kg/yr/eV_nr], coherent SI scattering, Helm form factor ~1 (q < 100 MeV)."""
    v0, vE, vesc = core.halo_c(halo)
    mN, A = target['m_N'], target['A']
    mu_n, mu_N = reduced_mass(m_chi_eV, M_NUCLEON), reduced_mass(m_chi_eV, mN)
    E = np.asarray(E_R_eV, float)
    q = np.sqrt(2 * mN * E)
    vmin = q / (2 * mu_N)
    rho = RHO_DM_GEV_CM3 * 1e9 / CM ** 3
    r = rho * sig_n_cm2 * CM ** 2 * A ** 2 / (2 * m_chi_eV * mu_n ** 2) * F_med_nuclear(q, m_phi_eV) ** 2 \
        * core.eta_shm(vmin, v0, vE, vesc)
    return r * KG * YEAR


def nuclear_ee_spectrum(m_chi_eV, sig_n_cm2=1.0, m_phi_eV=np.inf, Emax_ee=50.0, dE=0.01, halo=None, quench=lindhard_quenching):
    """Nuclear-recoil spectrum in electron-equivalent energy (events/kg/yr/eV_ee) on a grid 0..Emax_ee."""
    v0, vE, vesc = core.halo_c(halo)
    mN = SI['m_N']
    ERmax = 2 * reduced_mass(m_chi_eV, mN) ** 2 * (vE + vesc) ** 2 / mN
    ER = np.geomspace(1.0, max(ERmax, 1.1), 3000)
    Eee = quench(ER) * ER
    dEee = np.gradient(Eee, ER)
    R = dRdER(ER, m_chi_eV, sig_n_cm2, m_phi_eV, halo=halo) / dEee
    Eg = np.arange(dE, Emax_ee + 0.5 * dE, dE)
    return Eg, np.interp(Eg, Eee, R, left=0.0, right=0.0)
