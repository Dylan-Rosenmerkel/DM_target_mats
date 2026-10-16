"""Thermal (dark) carrier generation for narrow-gap targets."""
import numpy as np
from scipy.optimize import brentq
from . import constants as C


def eff_dos(T, m_over_me, valleys=1):
    """Effective density of states N_c (cm^-3) for a parabolic band."""
    kT = C.k_B * T
    m = m_over_me * C.m_e
    N = 2 * valleys * (m * kT / (2 * np.pi)) ** 1.5   # eV^3
    return N / C.hbarc_eVcm**3


def n_intrinsic(Eg, T, me_star=0.1, mh_star=0.1, gc=1, gv=1):
    """Intrinsic carrier density (cm^-3)."""
    Nc = eff_dos(T, me_star, gc)
    Nv = eff_dos(T, mh_star, gv)
    return np.sqrt(Nc * Nv) * np.exp(-Eg / (2 * C.k_B * T))


def srh_dark_rate(Eg, T, volume_cm3, tau_s=1e-3, **kw):
    """Depletion-region SRH generation  G = n_i V / (2 tau)  [carriers/s]."""
    return n_intrinsic(Eg, T, **kw) * volume_cm3 / (2 * tau_s)


def T_max(Eg, max_rate_per_s, volume_cm3, tau_s=1e-3, **kw):
    """Highest temperature keeping SRH thermal generation below max_rate."""
    f = lambda T: np.log(srh_dark_rate(Eg, T, volume_cm3, tau_s, **kw)) - np.log(max_rate_per_s)
    return brentq(f, 1e-3, 2000.0)
