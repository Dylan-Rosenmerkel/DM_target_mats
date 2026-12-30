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
import os

import numpy as np

from . import core
from .core import ALPHA, ME, AMU, CM, KG, YEAR, Q0, RHO_DM_GEV_CM3, reduced_mass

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


def measured_quenching(E_R_eV, model='impact'):
    """Si ionization efficiency from measurements (report App. B):
      'impact'    (default): IMPACT, PRL 131 (2023) 091801, published power law Y = 0.302 (E_R/10 keV)^0.261 fitted to their
                  0.10-3.9 keVnr data; Lindhard above 10 keV (equal there by construction). Below 0.1 keVnr: the same power law
                  (no threshold seen down to 0.1 keVnr; extrapolation).
      'impact_cut' (conservative): as 'impact' but zero yield below 0.1 keVnr, the lowest measured point (no extrapolation).
      'chavarria' (low edge): Chavarria et al. PRD 94 (2016) 082007 (0.68-2.28 keVnr) joined to Izraelevitch et al. JINST 12
                  (2017) P06014 (1.79-20.7 keVnr), Lindhard above; below 0.68 keVnr a power law Q ~ E^0.6 fitted to the lowest
                  Chavarria points (an assumption; IMPACT lies above it at 0.1-0.5 keVnr)."""
    E = np.asarray(E_R_eV, float) / 1e3
    if model in ('impact', 'impact_cut'):
        y = np.where(E < 10.0, 0.302 * (np.maximum(E, 1e-6) / 10.0) ** 0.261, lindhard_quenching(E_R_eV))
        return np.where(E < 0.1, 0.0, y) if model == 'impact_cut' else y
    ref = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'audit', 'ref')
    ch = np.loadtxt(os.path.join(ref, 'si_quenching_chavarria2016.csv'), delimiter=',', comments='#')
    iz = np.loadtxt(os.path.join(ref, 'si_quenching_izraelevitch2017.csv'), delimiter=',', comments='#')
    e = np.r_[ch[:, 1], iz[:, 0]]
    q = np.r_[ch[:, 0] / ch[:, 1], iz[:, 1]]
    o = np.argsort(e)
    e, q = e[o], q[o]
    slope = np.polyfit(np.log(ch[:5, 1]), np.log(ch[:5, 0] / ch[:5, 1]), 1)[0]
    out = np.exp(np.interp(np.log(np.clip(E, e[0], e[-1])), np.log(e), np.log(q)))
    out = np.where(E < e[0], q[0] * (np.maximum(E, 1e-6) / e[0]) ** slope, out)
    return np.where(E > e[-1], lindhard_quenching(E_R_eV), out)


def nuclear_ee_spectrum(m_chi_eV, sig_n_cm2=1.0, m_phi_eV=np.inf, Emax_ee=50.0, dE=0.01, halo=None, quench=lindhard_quenching):
    """Nuclear-recoil spectrum in electron-equivalent energy (events/kg/yr/eV_ee) on a grid 0..Emax_ee."""
    v0, vE, vesc = core.halo_c(halo)
    mN = SI['m_N']
    ERmax = 2 * reduced_mass(m_chi_eV, mN) ** 2 * (vE + vesc) ** 2 / mN
    ER = np.geomspace(1.0, max(ERmax, 1.1), 3000)
    Eee = quench(ER) * ER
    ok = Eee > 0                        # recoils below an ionization threshold give no charge (and dE_ee/dE_R = 0 there)
    if ok.sum() < 2:
        Eg = np.arange(dE, Emax_ee + 0.5 * dE, dE)
        return Eg, np.zeros_like(Eg)
    ER, Eee = ER[ok], Eee[ok]
    dEee = np.gradient(Eee, ER)
    R = dRdER(ER, m_chi_eV, sig_n_cm2, m_phi_eV, halo=halo) / dEee
    Eg = np.arange(dE, Emax_ee + 0.5 * dE, dE)
    return Eg, np.interp(Eg, Eee, R, left=0.0, right=0.0)


# ---------------------------------------------------------------------------------------------------- Migdal effect (Si crystal)
# Knapen, Kozaczuk & Lin, PRL 127 (2021) 081805 (arXiv:2011.09496) Eq. 6 and DarkELF (arXiv:2104.12786) Eqs. 15-24: in the soft
# limit, the recoiling ion (velocity v_N) shakes off electronic excitations with probability
#     dP/domega = 4 alpha / omega^4 Int d^3k/(2pi)^3 Z_ion(k)^2 |v_N.k|^2/k^2 Im[-1/eps(k, omega)]
#               = E_N * I(omega),   I(omega) = 4 alpha / (3 pi^2 omega^4 m_N) Int dk k^2 Z_ion(k)^2 Im[-1/eps(k, omega)]
# and the rate factorises: dR/domega = rho_chi/(m_N m_chi) I(omega) Int d^3v f(v) v J(v, omega),
#     J = Int dE_N E_N dsigma/dE_N,   dsigma/dE_N = A^2 sigma_n m_N |F_med(q_N)|^2 / (2 mu_n^2 v^2),   q_N^2 = 2 m_N E_N,
# with q_N between q_pm = v mu_N (1 +- sqrt(1 - 2 omega/(v^2 mu_N))) (energy conservation including omega), and E_N above
# E_N^th = 4 omega_ph (impulse approximation; DarkELF default). Z_ion(k): nucleus minus the 10 core electrons (1s2 2s2 2p6),
# Z_ion = 14 - 10 F_core(k) with Slater-orbital core form factors (Z_ion -> 4 at small k, -> 14 at k >> 1/r_core);
# DarkELF uses tabulated ionic form factors (same limits).
OMEGA_PH_SI = 0.033       # eV, mean optical/acoustic phonon energy scale of Si used for the impulse-approximation threshold


def _core_form_factor(k_eV, Z=14):
    """Fourier transform of the Si core density (Slater exponents: 1s zeta = (Z-0.30)/1, n=2 shell zeta = (Z-4.15)/2), per e-."""
    a0 = 1 / (ALPHA * ME)
    r = np.linspace(1e-6, 3.0, 4000) * a0
    z1, z2 = (Z - 0.30) / a0, (Z - 4.15) / 2 / a0
    rho1 = np.exp(-2 * z1 * r)                     # |1s|^2
    rho2 = r ** 2 * np.exp(-2 * z2 * r)            # |2s|^2 ~ |2p|^2 (Slater n=2)
    w1 = rho1 * r ** 2 / np.trapezoid(rho1 * r ** 2, r)
    w2 = rho2 * r ** 2 / np.trapezoid(rho2 * r ** 2, r)
    k = np.atleast_1d(np.asarray(k_eV, float))
    kr = np.outer(k, r)
    j0 = np.sinc(kr / np.pi)
    return (2 * np.trapezoid(j0 * w1, r, axis=1) + 8 * np.trapezoid(j0 * w2, r, axis=1)) / 10.0


def Z_ion(k_eV, Z=14, n_core=10):
    return Z - n_core * _core_form_factor(k_eV, Z)


def migdal_I(resp, omega_eV, nk=500, zion=None):
    """I(omega) = (1/E_N) dP/domega [1/eV^2] from the target's loss function."""
    tab = resp['table']
    mN = SI['m_N']
    k = np.geomspace(1.0, 50.0 * core.HBARC_EV_A, nk)           # 1 eV .. 50 1/A (the package's q range)
    Z2 = (Z_ion(k) if zion is None else np.full_like(k, zion)) ** 2
    out = []
    for w in np.atleast_1d(omega_eV):
        out.append(np.trapezoid(k ** 3 * Z2 * tab(k, np.full_like(k, w)), np.log(k)))
    w = np.atleast_1d(np.asarray(omega_eV, float))
    return 4 * ALPHA / (3 * np.pi ** 2 * w ** 4 * mN) * np.array(out)


def migdal_dRdomega(resp, omega_eV, m_chi_eV, sig_n_cm2=1.0, m_phi_eV=np.inf, halo=None, E_th_N=4 * OMEGA_PH_SI, nv=400,
                    zion=None):
    """Migdal spectrum dR/domega [events/kg/yr/eV] in the electronic energy omega (nuclear-recoil energy not added)."""
    v0, vE, vesc = core.halo_c(halo)
    mN, A = SI['m_N'], SI['A']
    muN, mun = reduced_mass(m_chi_eV, mN), reduced_mass(m_chi_eV, M_NUCLEON)
    vmax = vE + vesc
    vg = np.linspace(1e-6, vmax, nv + 1)
    eta = core.eta_shm(vg, v0, vE, vesc)
    g_v = -np.gradient(eta, vg)                    # f(v)/v  (speed distribution over v): d^3v f(v) v J = dv [f/v] v^2 J
    omega = np.atleast_1d(np.asarray(omega_eV, float))
    I = migdal_I(resp, omega, zion=zion)
    rho = RHO_DM_GEV_CM3 * 1e9 / CM ** 3
    out = np.zeros_like(omega)
    qth = np.sqrt(2 * mN * E_th_N)
    for i, w in enumerate(omega):
        disc = 1 - 2 * w / (vg ** 2 * muN)
        ok = disc > 0
        if not ok.any():
            continue
        qp = vg[ok] * muN * (1 + np.sqrt(disc[ok]))
        qm = np.maximum(vg[ok] * muN * (1 - np.sqrt(disc[ok])), qth)
        good = qp > qm
        Jv = np.zeros(ok.sum())
        for j in np.where(good)[0]:
            q = np.geomspace(qm[j], qp[j], 120)
            EN = q * q / (2 * mN)
            Fm = F_med_nuclear(q, m_phi_eV) ** 2
            # Int dE_N E_N F^2 with dE_N = q dq / m_N -> d(ln q) q^2/m_N
            Jv[j] = np.trapezoid(EN * Fm * q * q / mN, np.log(q))
        # J(v) = A^2 sigma m_N/(2 mu_n^2 v^2) Int dE_N E_N F^2 ; Int d^3v f v J = Int dv (f/v) v^2 J
        integrand = np.zeros_like(vg)
        integrand[ok] = g_v[ok] * A ** 2 * sig_n_cm2 * CM ** 2 * mN / (2 * mun ** 2) * Jv
        out[i] = rho / (mN * m_chi_eV) * I[i] * np.trapezoid(integrand, vg)
    return out * KG * YEAR


def migdal_spectrum(resp, m_chi_eV, sig_n_cm2=1.0, m_phi_eV=np.inf, dE=0.05, Emax=50.0, **kw):
    v0, vE, vesc = core.halo_c(kw.get('halo'))
    top = min(Emax, 0.5 * reduced_mass(m_chi_eV, SI['m_N']) * (vE + vesc) ** 2, resp['omega_max_eV'])
    Eg = resp['E_gap_eV']
    if top <= Eg:
        return np.array([]), np.array([])
    E = np.arange(Eg, top + 0.5 * dE, dE)
    return E, migdal_dRdomega(resp, E, m_chi_eV, sig_n_cm2, m_phi_eV, **kw)
