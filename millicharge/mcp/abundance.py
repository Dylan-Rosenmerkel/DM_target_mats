"""Freeze-in relic abundance of millicharged particles, Omega_MCP(Q, m) h^2, from the Boltzmann equation.

MCPs (Dirac, charge Q e, massless mediator: SM photon or a kinetically mixed ultralight dark photon, Q = kappa g_chi / e) never
thermalise for Q << 1e-8; their number grows from SM processes and freezes in when T drops below max(m_chi, m_f):

  dY/dT = -2 gamma(T) / (s(T) H(T) T),   Y = n_(chi + chibar) / s,   Omega h^2 = m_chi Y s_0 / (rho_c / h^2)

gamma = pair-production rate density, two channels:
  * f fbar -> gamma* -> chi chibar  (f = e, mu), Maxwell-Boltzmann thermal average (Gondolo & Gelmini 1991):
        gamma = g_f^2 T / (32 pi^4) Integral ds sigma(s) s (s - 4 m_f^2) / sqrt(s) K1(sqrt(s)/T),
        sigma = (4 pi alpha^2 Q^2 / 3s) (beta_chi / beta_f) (1 + 2 m_chi^2/s)(1 + 2 m_f^2/s)
  * plasmon decay gamma* -> chi chibar (dominant for m_chi below the plasma frequency; Dvorkin, Lin & Schutz, PRD 99, 115009 (2019)):
        transverse plasmons, 2 polarisations, asymptotic mass m_T = sqrt(3/2) omega_p,
        omega_p^2 = (4 alpha / pi) Sum_f Integral dp (p^2/E)(1 - p^2/(3E^2)) 2 f_FD(E)  (relativistic QED plasma, Braaten & Segel 1993),
        width Gamma_0 = (alpha Q^2 m_T / 3)(1 + 2 m_chi^2/m_T^2) sqrt(1 - 4 m_chi^2/m_T^2), Bose-Einstein plasmon occupation.
  The longitudinal plasmon is neglected (its residue vanishes at large k); with Z_T = 1 and a k-independent m_T this is an
  approximation at the factor ~2 level for m_chi < ~100 keV. Validated against the published freeze-in line in tests/test_mcp.py.
Freeze-in yields scale exactly as Q^2 (production ~ Q^2, no back-reaction), so Omega(Q) = Omega(1) Q^2 and an MCP population with
any Q exists with abundance fraction f = (Q / Q_relic(m))^2 (the irreducible 'millicharged background', Iles, Heeba & Schutz,
PRL 134, 121002 (2025)).
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import kn

from .constants import ALPHA, ME, MMU, MPL, OMEGA_DM_H2, S0_CM3, RHO_C_H2_GEV_CM3

# effective relativistic degrees of freedom (T in MeV; standard model, Husdal 2016 values to ~5%)
_GS = np.array([(0.01, 3.36, 3.91), (0.05, 3.40, 4.00), (0.1, 4.30, 5.20), (0.2, 7.00, 7.60), (0.5, 10.0, 10.4), (1.0, 10.75, 10.75),
                (20.0, 10.9, 10.9), (50.0, 14.2, 14.2), (100.0, 17.5, 17.5), (150.0, 20.5, 20.5), (200.0, 61.75, 61.75),
                (1e3, 80.0, 80.0), (1e4, 96.0, 96.0), (1e6, 106.75, 106.75)])


def gstar(T_eV):
    lt = np.log(np.clip(T_eV / 1e6, _GS[0, 0], _GS[-1, 0]))
    return np.interp(lt, np.log(_GS[:, 0]), _GS[:, 1]), np.interp(lt, np.log(_GS[:, 0]), _GS[:, 2])


def hubble(T):
    g, _ = gstar(T)
    return 1.66 * np.sqrt(g) * T ** 2 / MPL


def entropy(T):
    _, gs = gstar(T)
    return 2 * np.pi ** 2 / 45 * gs * T ** 3


def sigma_annihilation(s, m_chi, m_f, Q=1.0):
    if s <= 4 * max(m_chi, m_f) ** 2:
        return 0.0
    bc, bf = np.sqrt(1 - 4 * m_chi ** 2 / s), np.sqrt(1 - 4 * m_f ** 2 / s)
    return 4 * np.pi * ALPHA ** 2 * Q ** 2 / (3 * s) * bc / bf * (1 + 2 * m_chi ** 2 / s) * (1 + 2 * m_f ** 2 / s)


def gamma_annihilation(T, m_chi, m_f, Q=1.0, g_f=2):
    """Rate density of f fbar -> chi chibar (pairs / volume / time, eV^4), Maxwell-Boltzmann statistics."""
    smin = 4 * max(m_chi, m_f) ** 2
    x0 = np.sqrt(smin) / T
    if x0 > 80:
        return 0.0
    # substitute s = T^2 x^2: ds = 2 T^2 x dx
    f = lambda x: sigma_annihilation(T * T * x * x, m_chi, m_f, Q) * (T * T * x * x) * (T * T * x * x - 4 * m_f ** 2) / (T * x) * kn(1, x) * 2 * T * T * x
    val = quad(f, x0, x0 + 60, limit=200)[0]
    return g_f ** 2 * T / (32 * np.pi ** 4) * val


def plasma_frequency(T):
    """omega_p^2 = (4 alpha/pi) Sum_f Integral dp p^2/E (1 - p^2/3E^2) * 2 f_FD (f = e, mu)."""
    tot = 0.0
    for m in (ME, MMU):
        if m / T > 60:
            continue
        g = lambda p: p * p / np.sqrt(p * p + m * m) * (1 - p * p / (3 * (p * p + m * m))) * 2 / (np.exp(np.sqrt(p * p + m * m) / T) + 1)
        tot += quad(g, 0, 60 * T + m, limit=200)[0]
    return np.sqrt(4 * ALPHA / np.pi * tot)


def gamma_plasmon(T, m_chi, Q=1.0):
    """Rate density of transverse-plasmon decays gamma_T* -> chi chibar (pairs / volume / time)."""
    mT = np.sqrt(1.5) * plasma_frequency(T)
    if mT <= 2 * m_chi:
        return 0.0
    G0 = ALPHA * Q ** 2 * mT / 3 * (1 + 2 * m_chi ** 2 / mT ** 2) * np.sqrt(1 - 4 * m_chi ** 2 / mT ** 2)
    # 2 polarisations * Integral d^3k/(2pi)^3 f_B(omega) (m_T/omega) Gamma_0
    integ = quad(lambda k: k * k / np.sqrt(k * k + mT * mT) / np.expm1(np.sqrt(k * k + mT * mT) / T), 0, 60 * T + mT, limit=200)[0]
    return 2 * G0 * mT / (2 * np.pi ** 2) * integ


def yield_Y(m_chi, Q=1.0, T_max=None, T_min=None, channels=('e', 'mu', 'plasmon'), n=160):
    """Y = n_(chi+chibar)/s today from freeze-in (integrated from T_max down to T_min)."""
    T_max = T_max or max(30 * m_chi, 3e9)            # 3 GeV: well above the IR-dominated production
    T_min = T_min or min(m_chi, ME) / 30
    Ts = np.geomspace(T_min, T_max, n)
    rate = np.zeros_like(Ts)
    for i, T in enumerate(Ts):
        g = 0.0
        if 'e' in channels:
            g += gamma_annihilation(T, m_chi, ME, Q)
        if 'mu' in channels:
            g += gamma_annihilation(T, m_chi, MMU, Q)
        if 'plasmon' in channels:
            g += gamma_plasmon(T, m_chi, Q)
        rate[i] = 2 * g / (entropy(T) * hubble(T) * T)
    return float(np.trapezoid(rate * Ts, np.log(Ts)))


def omega_h2(m_chi_eV, Q=1.0, **kw):
    return m_chi_eV / 1e9 * yield_Y(m_chi_eV, 1.0, **kw) * Q ** 2 * S0_CM3 / RHO_C_H2_GEV_CM3


def Q_relic(m_chi_eV, **kw):
    """Charge for which freeze-in alone gives the full DM abundance."""
    return float(np.sqrt(OMEGA_DM_H2 / omega_h2(m_chi_eV, 1.0, **kw)))


def abundance_fraction(Q, m_chi_eV, mode='all_dm', f_fixed=1.0, Qrel=None):
    """Local MCP fraction f = rho_MCP/rho_DM: 'all_dm' -> 1; 'fixed' -> f_fixed; 'freeze_in' -> (Q/Q_relic)^2 (capped at 1:
    larger Q overproduces and is excluded by the DM abundance itself)."""
    if mode == 'all_dm':
        return np.ones_like(np.asarray(Q, float))
    if mode == 'fixed':
        return np.full_like(np.asarray(Q, float), f_fixed)
    if mode == 'freeze_in':
        qr = Qrel if Qrel is not None else Q_relic(m_chi_eV)
        return np.minimum((np.asarray(Q, float) / qr) ** 2, 1.0)
    raise ValueError(mode)
