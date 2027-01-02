"""Phonon-aware Migdal effect in silicon (Berghaus, Esposito, Essig & Sholapurkar, JHEP 01 (2023) 023, arXiv:2210.06490).

Why: higgs_portal.migdal_dRdomega uses the impulse/free-ion approximation (the struck nucleus is a free particle, E_N = q^2/2m_N,
and recoils below E_N^th = 4 omega_ph are dropped). That fails below m_chi ~ 50 MeV, where q^2/2m_N is comparable to the phonon
energies: the nucleus is bound in the lattice, and most Migdal events leave the crystal in its vibrational ground state (the
whole crystal recoils, no phonon). 2210.06490 replaces the free nucleus by the lattice dynamic structure factor S(q, E).

Rate (2210.06490 Eq. 5.3, isotropic velocity distribution and structure factor, diagonal K = Q; equation numbers refer to the
arXiv source, compiled):

    dR/domega = rho alpha A^2 sigma_n / (3 pi^2 m_N^3 m_chi mu_n^2 omega^4)
                * Int dk k^2 Z_ion(k)^2 Im[-1/eps(k, omega)]
                * Int dq q^3 F_med(q)^2  (3/2) Int_{-1}^{1} dc c^2  Int dE S(|q - k|, E) eta(v_min),
    v_min = (omega + E)/q + q/(2 m_chi)

  - q: momentum the DM gives up; k: momentum of the electronic excitation; |q - k|^2 = q^2 + k^2 - 2 q k c goes to the lattice;
    E: energy left in the lattice (phonons); the measured energy is omega.
  - The prefactor and the k-integral are those of higgs_portal.migdal_I (Knapen, Kozaczuk & Lin 2011.09496 Eq. 6): with
    S = delta(E - q^2/2m_N) (free ion, q >> k) this reduces term by term to higgs_portal.migdal_dRdomega with E_N^th = 0 (tested).
  - "factorized" (2210.06490 Eq. 5.4): q >> k, so S(|q - k|, E) -> S(q, E) and (3/2) Int dc c^2 -> 1; valid for m_chi >~ 10 MeV.
    "exact" keeps the angle: needed at low mass, where q ~ m_chi v is comparable to the electron momenta (<~ 20 keV).

Structure factor: incoherent harmonic crystal (2210.06490 Eqs. 4.2-4.6), Poisson sum over the phonon number p,

    S(q, E) = sum_p  e^{-2W} (2W)^p / p!  t_p(E),     2W(q) = (q^2 / 2 m_N) <(2n+1)/E_ph>,
    t_0 = delta(E),  t_1(E) = g(|E|) [n(|E|) + Theta(E)] / |E| / <(2n+1)/E_ph>,  t_p = t_1 * t_{p-1}  (convolution)

g = Si phonon DOS (normalised to 1), n = Bose factor at temperature T (T = 0 in 2210.06490; DAMIC-M runs at ~130 K, where
<(2n+1)/E> is 38% larger than at T = 0). Exact recursion for p <= P_EXACT, then the "improved impulse approximation" (Eq. 4.11):
t_p = Gaussian with mean p mu_1 and variance p var_1 (mu_1, var_1: mean and variance of t_1). The Poisson sum reproduces the
impulse approximation (mean q^2/2m_N, variance (q^2/2m_N) <E_ph>) at large q; for q > Q_SPLIT this single Gaussian is used, and
the factorized form (q >> k there).

Inputs: the loss function package (core.si_response), Z_ion(k) ('slater' = higgs_portal.Z_ion, 'darkelf' = tabulated ionic form
factor of DarkELF, or a number) and the phonon DOS (Si_pDoS.dat, read from a DarkELF checkout: $CCDARK_SENS_DARKELF_DIR/data/Si).
"""
import os

import numpy as np
from scipy.special import gammaln

from . import core
from .core import ALPHA, CM, KG, YEAR, RHO_DM_GEV_CM3, reduced_mass, HBARC_EV_A
from .higgs_portal import SI, M_NUCLEON, F_med_nuclear, Z_ion as Z_ion_slater

EXT = (os.path.join(os.environ['CCDARK_SENS_DARKELF_DIR'], 'data', 'Si') if os.environ.get('CCDARK_SENS_DARKELF_DIR')
       else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data'))   # DarkELF data tables (read only): Si_pDoS.dat, Si_Zion.dat
KB_EV = 8.617333262e-5
P_EXACT = 10            # exact recursion up to this phonon number (2210.06490 uses 10), Gaussians above
P_MAX = 48              # phonon numbers carried explicitly for q < Q_SPLIT
Q_SPLIT = 150e3         # eV: above, single impulse Gaussian + factorized form (2W(150 keV) ~ 14 at T = 0)


# ------------------------------------------------------------------------------------------------------- structure factor
def load_dos(path=None):
    """Si phonon DOS (E [eV], g normalised to 1), extended below the first tabulated point with a Debye g ~ E^2 tail."""
    path = path or os.path.join(EXT, 'Si_pDoS.dat')
    if not os.path.exists(path):
        raise FileNotFoundError(f'{path}: set CCDARK_SENS_DARKELF_DIR to a DarkELF checkout (data/Si/Si_pDoS.dat is read, no code run)')
    E, g = np.loadtxt(path).T
    Ed = np.linspace(0.0, E[0], 12, endpoint=False)[1:]
    E, g = np.concatenate([Ed, E]), np.concatenate([g[0] * (Ed / E[0]) ** 2, g])
    return E, g / np.trapezoid(g, E)


class LatticeSF:
    """Incoherent harmonic dynamic structure factor of a monatomic cubic crystal from its phonon DOS."""

    def __init__(self, m_N=SI['m_N'], dos=None, T_K=0.0, dE=1e-3, p_exact=P_EXACT, p_max=P_MAX):
        Eph, g = dos if dos is not None else load_dos()
        self.m_N, self.T_K, self.dE = m_N, T_K, dE
        nb = 1.0 / np.expm1(Eph / (KB_EV * T_K)) if T_K > 0 else np.zeros_like(Eph)
        self.inv_E = np.trapezoid(g * (2 * nb + 1) / Eph, Eph)         # <(2n+1)/E>  [1/eV]
        self.mean_E = np.trapezoid(g * Eph, Eph)                        # <E> (T = 0 impulse width), diagnostic
        emax = Eph[-1]
        lo = -emax * (6 if T_K > 0 else 0)                               # phonon absorption at T > 0 (a few phonons at most)
        self.E = np.arange(lo, p_max * emax * 1.15 + 0.5, dE)
        E = self.E
        a = np.abs(E)
        gi = np.interp(a, Eph, g, left=0.0, right=0.0)
        ni = np.where(a > 0, 1.0 / np.expm1(np.maximum(a, 1e-12) / (KB_EV * T_K)), 0.0) if T_K > 0 else np.zeros_like(E)
        t1 = np.where(a > 0, gi * (ni + (E > 0)) / np.maximum(a, 1e-12), 0.0)
        t1 /= np.trapezoid(t1, E)
        self.mu1 = np.trapezoid(E * t1, E)                               # 1/<1/E> at T = 0
        self.var1 = np.trapezoid(E * E * t1, E) - self.mu1 ** 2          # Delta-tilde^2 of 2210.06490 Eq. 4.11
        i0 = int(round(-lo / dE))                                        # index of E = 0
        T = np.zeros((p_max + 1, len(E)))
        T[0, i0] = 1.0 / dE                                              # delta(E) on the grid
        T[1] = t1
        for p in range(2, p_max + 1):
            if p <= p_exact:
                full = np.convolve(T[p - 1], t1) * dE                    # length 2N-1, E index shift by i0
                T[p] = full[i0:i0 + len(E)]
            else:
                s2 = p * self.var1
                T[p] = np.exp(-0.5 * (E - p * self.mu1) ** 2 / s2) / np.sqrt(2 * np.pi * s2)
        self.T = T
        self.p = np.arange(p_max + 1)

    def two_W(self, q):
        return np.asarray(q, float) ** 2 / (2 * self.m_N) * self.inv_E

    def poisson(self, q):
        """e^{-2W} (2W)^p / p! for p = 0..p_max, shape q.shape + (p_max+1,)."""
        x = np.maximum(self.two_W(q), 1e-300)[..., None]
        return np.exp(self.p * np.log(x) - x - gammaln(self.p + 1))

    def S(self, q, E):
        """S(q, E) on arbitrary E (delta at E = 0 drawn on one grid cell), for plots and tests."""
        w = self.poisson(np.atleast_1d(q))
        return w @ np.array([np.interp(E, self.E, Tp, left=0.0, right=0.0) for Tp in self.T])

    def ia_moments(self, q):
        """Mean and variance of the full Poisson mixture (the impulse approximation Gaussian): E_r and E_r <E> at T = 0."""
        tw = self.two_W(q)
        return tw * self.mu1, tw * (self.var1 + self.mu1 ** 2)


# ------------------------------------------------------------------------------------------------------------- Z_ion(k)
def zion_fn(kind='slater'):
    if kind == 'slater':
        return Z_ion_slater
    if kind == 'darkelf':
        k, z = np.loadtxt(os.path.join(EXT, 'Si_Zion.dat'), skiprows=1).T
        return lambda kk: np.interp(kk, k, z)                           # DarkELF: constant extrapolation at both ends
    return lambda kk: np.full_like(np.asarray(kk, float), float(kind))


# ------------------------------------------------------------------------------------------------------------------ rate
def _trap_weights(x):
    """Trapezoid-rule weights on the grid x (sum_i w_i f_i = trapezoid(f, x))."""
    w = np.zeros_like(x)
    d = np.diff(x)
    w[:-1] += 0.5 * d
    w[1:] += 0.5 * d
    return w


def _eta_interp(halo):
    v0, vE, vesc = core.halo_c(halo)
    vmax = vE + vesc
    vg = np.linspace(0.0, vmax, 4001)
    eg = core.eta_shm(vg, v0, vE, vesc)
    return (lambda v: np.interp(v, vg, eg, right=0.0)), vmax


def dRdomega(resp, omega_eV, m_chi_eV, sig_n_cm2=1.0, m_phi_eV=np.inf, sf=None, T_K=0.0, mode='exact', zion='slater',
             halo=None, nq=160, nk=640, nc=24, q_split=Q_SPLIT, k_max_eV=None):
    """Migdal spectrum dR/domega [events/kg/yr/eV] with the lattice structure factor.

    mode: 'exact' (keep |q - k| and the angle, 2210.06490 Eq. 5.3) or 'factorized' (q >> k, Eq. 5.4).
    sf: a LatticeSF (built once and reused: building costs ~1 s); else built for T_K.
    sigma_n: reference DM-nucleon cross section at q -> 0 (heavy mediator: identical to 2210.06490's sigma_n-bar at q0 = m v0).
    Light mediator: F_med_nuclear = m_phi^2/(q^2 + m_phi^2) normalised at q = 0, as in higgs_portal (NOT at q0 = m_chi v0).
    k_max_eV: upper end of the electron-momentum integral (default: the package's 50 1/A); DarkELF's GPAW table stops at 22.5 keV."""
    sf = sf or LatticeSF(T_K=T_K)
    eta, vmax = _eta_interp(halo)
    mN, A = SI['m_N'], SI['A']
    mun = reduced_mass(m_chi_eV, M_NUCLEON)
    omega = np.atleast_1d(np.asarray(omega_eV, float))
    out = np.zeros_like(omega)
    ok = (omega > 0) & (omega < 0.5 * m_chi_eV * vmax ** 2 - min(sf.E[0], 0.0))
    if not ok.any():
        return out * KG * YEAR
    w = omega[ok]
    rho = RHO_DM_GEV_CM3 * 1e9 / CM ** 3
    C0 = rho * ALPHA * A ** 2 * sig_n_cm2 * CM ** 2 / (3 * np.pi ** 2 * mN ** 3 * m_chi_eV * mun ** 2)

    # electron side: Wk[i, j] = k^3 Z^2 ELF(k_j, omega_i) dln k  (so that sum_j Wk = Int dk k^2 Z^2 ELF)
    k = np.geomspace(1.0, k_max_eV or 50.0 * HBARC_EV_A, nk)                         # k_max_eV: truncate the electron momentum
    dlnk = _trap_weights(np.log(k))
    Z2 = zion_fn(zion)(k) ** 2
    tab = resp['table']
    Wk = np.array([k ** 3 * Z2 * tab(k, np.full_like(k, wi)) * dlnk for wi in w])
    Wk = np.nan_to_num(Wk)
    Wsum = Wk.sum(1)

    # DM side: q from the smallest allowed (E -> E_min, omega_min) to 2 m v_max
    e_lo = max(w.min() + min(sf.E[0], 0.0), 1e-3)
    q_lo = m_chi_eV * vmax * (1 - np.sqrt(max(1 - 2 * e_lo / (m_chi_eV * vmax ** 2), 0.0)))
    q_hi = 2 * m_chi_eV * vmax
    q = np.geomspace(max(q_lo, 1e-2) * 0.999, q_hi, nq)
    dlnq = _trap_weights(np.log(q))
    Fq = q ** 4 * np.broadcast_to(F_med_nuclear(q, m_phi_eV), q.shape) ** 2 * dlnq       # dq q^3 F^2 = dln q q^4 F^2
    inner = np.zeros((len(w), nq))                                                     # [omega, q]

    low = q < q_split
    if low.any():
        ql = q[low]
        # M[q, omega, p] = Int dE t_p(E) eta((omega + E)/q + q/2m)
        Eg = sf.E
        keep = sf.T.max(0) > 1e-12 * sf.T.max()
        Eg, Tg = Eg[keep], sf.T[:, keep] * sf.dE
        if mode == 'exact':
            xc, wc = np.polynomial.legendre.leggauss(nc)
            wc2 = 1.5 * wc * xc ** 2
        for jq, qq in enumerate(ql):
            H = eta((w[:, None] + Eg[None, :]) / qq + qq / (2 * m_chi_eV))              # [omega, E]
            M = H @ Tg.T                                                                 # [omega, p]
            if mode == 'exact':
                # X[k, p] = (3/2) Int dc c^2 Pois(p; 2W(|q - k|))
                q2 = qq ** 2 + k[:, None] ** 2 - 2 * qq * k[:, None] * xc[None, :]        # [k, c]
                X = np.einsum('kcp,c->kp', sf.poisson(np.sqrt(np.maximum(q2, 0.0))), wc2)
                Pbar = Wk @ X                                                             # [omega, p]
                inner[:, jq] = np.einsum('ip,ip->i', Pbar, M)
            else:
                inner[:, jq] = Wsum * (M @ sf.poisson(qq))
    hi = ~low
    if hi.any():
        # impulse Gaussian, factorized: Int dE N(E; E_r, s^2) eta((omega + E)/q + q/2m) by Gauss-Hermite
        xh, wh = np.polynomial.hermite_e.hermegauss(40)
        wh = wh / wh.sum()
        qh = q[hi]
        mu, var = sf.ia_moments(qh)
        Eh = mu[None, :] + np.sqrt(var)[None, :] * xh[:, None]                            # [node, q]
        G = np.einsum('n,inq->iq', wh, eta((w[:, None, None] + Eh[None]) / qh[None, None, :] + qh[None, None, :] / (2 * m_chi_eV)))
        inner[:, hi] = Wsum[:, None] * G
    out[ok] = C0 / w ** 4 * (inner @ Fq)
    return out * KG * YEAR


def spectrum(resp, m_chi_eV, sig_n_cm2=1.0, m_phi_eV=np.inf, dE=0.05, Emax=50.0, sf=None, **kw):
    """(E, dR/dE) on gap .. min(Emax, kinematic end, table end), events/kg/yr/eV."""
    v0, vE, vesc = core.halo_c(kw.get('halo'))
    top = min(Emax, 0.5 * m_chi_eV * (vE + vesc) ** 2, resp['omega_max_eV'])
    Eg = resp['E_gap_eV']
    if top <= Eg:
        return np.array([]), np.array([])
    E = np.arange(Eg, top + 0.5 * dE, dE)
    return E, dRdomega(resp, E, m_chi_eV, sig_n_cm2, m_phi_eV, sf=sf, **kw)


def darkelf_gpaw_response(path=None, rho_g_cm3=2.33, E_gap_eV=1.11):
    """The DarkELF Si GPAW (RPA + local fields) loss function as a response package: the ELF used by 2210.06490 and by DarkELF's
    Migdal rates. k <= 22.5 keV and a coarse omega grid (0.2-1 eV); zero above its last k (no large-q tail). Cross-check only."""
    from .core import response_from_arrays
    path = path or os.path.join(EXT, 'Si_gpaw_withLFE.dat')
    d = np.loadtxt(path, skiprows=1)
    om, kk = np.unique(d[:, 0]), np.unique(d[:, 1])
    d = d[np.lexsort((d[:, 1], d[:, 0]))]
    e1, e2 = d[:, 2].reshape(len(om), len(kk)), d[:, 3].reshape(len(om), len(kk))
    elf = np.nan_to_num(e2 / (e1 ** 2 + e2 ** 2))
    sel = kk > 0
    return response_from_arrays(kk[sel] / HBARC_EV_A, om, elf[:, sel].T, E_gap_eV, rho_g_cm3)
