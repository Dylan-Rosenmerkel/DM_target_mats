"""Band-gap narrowing (BGN) of n-type Si from finite-temperature RPA thermodynamics. No fitted parameter.

What the CCE model needs is the equilibrium hole density p0 in the n+ layer. With the electron density n and the reduced
Fermi level eta0 of the NON-interacting electron gas at that n, p0 = Nv exp(-(Eg0 - dEg)/kT) / exp(eta0) up to constants, and
the interactions enter only through

    dEg(n, T) = -[mu_x + mu_c + mu_ei](n, T) - [dmu_h_ring + dmu_h_ion](n, T)

  mu_x, mu_c : exchange and correlation parts of the ELECTRON chemical potential, d(F_x + F_c)/dn at fixed T, with F the
               free energy per volume of the 6-valley electron gas (anisotropic masses ml, mt, Fermi-Dirac at T):
               F_x  = finite-T Hartree-Fock exchange (intra-valley),
               F_c  = (kT/2) sum_n int d^3q/(2pi)^3 [ln(1 - v chi_e(q, i nu_n)) + v chi_e]   (RPA ring sum, Matsubara);
  mu_ei      : electron-donor part, d F_ei / dn at fixed donor density, F_ei = (N_I/2) int v (1/eps_e(q, 0) - 1)
               (random ionized donors in linear response = second order in the screened donor potential);
  dmu_h_ring : excess chemical potential of ONE minority hole in the electron gas (test particle; the ring sum
               differentiated with respect to the hole density at n_h -> 0):
               (kT/2) sum_n int v chi_h(q, i nu_n)/n_h [1 - 1/eps_e(q, i nu_n)];
  dmu_h_ion  : the hole in the random donor potential, second order: (N_I/2) int v^2 chi_h(q, 0)/n_h / eps_e(q, 0)^2.

Limits (tested in test_bgn_rpa.py): classical non-degenerate plasma (Debye-Hueckel: -e^2 ks/2 for the hole, -3/4 e^2 ks for the
electron); T = 0 exchange of the electron gas; a hole at rest (GW / second-order Born); Boltzmann static response (Dawson).
Hole response: heavy- and light-hole bands, isotropic with the k.p DOS masses at T, spherical-Luttinger overlap factors
(HH->HH (1 + 3 cos^2)/4, HH->LH 3 sin^2/4).

Units: eV, Angstrom. Research only; nothing in src/ is edited.
"""
from __future__ import annotations

import os
import sys

import numpy as np
from scipy.special import expit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'transport'))
import hole_mobility as hm  # noqa: E402

KB = 8.617333e-5
HB2M0 = 7.619964                    # hbar^2 / m0, eV A^2
EPS = 11.7
E2 = 14.39964 / EPS                 # e^2 / (4 pi eps0 eps), eV A
ML, MT = hm.ML, hm.MT               # our DFT conduction-valley masses (same as the mobility code)
MD = (ML * MT * MT) ** (1 / 3)      # isotropic mass in Herring-Vogt scaled coordinates (= DOS mass per valley)
NV = 6
CE = HB2M0 / (2 * MD)               # E = CE k~^2 in scaled coordinates


def g_aniso(ml=ML, mt=MT):
    """Angular average of q~^2/q^2 over the scaled-wavevector direction: the factor by which valley anisotropy rescales the
    (intra-valley) exchange energy. q^2 = (ml/md) q~_l^2 + (mt/md) q~_t^2."""
    md = (ml * mt * mt) ** (1 / 3)
    A, B = ml / md, mt / md
    c, w = np.polynomial.legendre.leggauss(64)
    c = 0.5 * (c + 1); w = 0.5 * w
    return float(np.sum(w / (B + (A - B) * c ** 2)))


# ------------------------------------------------------------------------------------------------ background screening
# The valence electrons screen every interaction with eps_b(q). 'const': eps_b = EPS for all q (standard effective-mass
# theory). 'resta': Resta's Thomas-Fermi model of the valence electrons [PRB 16, 2717 (1977)], whose only input besides the
# valence density (4 electrons per atom, a = 5.431 A) is EPS:  eps_b(q) = (qTF^2 + q^2) / (qTF^2 sin(qR)/(EPS q R) + q^2),
# sinh(qTF R)/(qTF R) = EPS. 'dft': eps_M(q) of the valence electrons from DFT (eps_si_gpaw.py: GPAW, PBE, RPA with local
# fields, directions [100], [110], [111]); the RPA@PBE eps_M(0) = 12.1 is brought to EPS by rescaling eps - 1, i.e. only the
# q dependence is taken from DFT. Each direction is interpolated (monotone cubic) in g(q) = [1/(eps - 1) - 1/(EPS - 1)]/q^2
# between the computed q (a polynomial fit leaves ~1 % residuals), g held at its first value below the smallest q (0.08-0.10
# 1/A) and 1/(eps - 1) grown as q^4 (the free-electron limit) beyond DFT_QMAX; those q do not matter here. eps_M(q) of a
# cubic crystal depends on the direction of q already at order q^2; the interaction uses the angular average of 1/eps by the
# 26-point Lebedev rule, <1/eps> = (2/7)/eps_100 + (16/35)/eps_110 + (9/35)/eps_111, exact for cubic harmonics up to l = 6
# (checked against a fourth direction, [211], in test_bgn_rpa.py; keeping only l <= 4 misses [110] by 2 % at 0.3 1/A).
BG_MODEL = 'const'
LFC_FACTOR = float(os.environ.get('BGN_LFC', '0'))       # 0 = RPA (default); 1 = Hubbard local-field factor; 2 = bracket
_A_SI = 5.431
_KF0 = (3 * np.pi ** 2 * 32 / _A_SI ** 3) ** (1 / 3)
RESTA_QTF = np.sqrt(4 * _KF0 / (np.pi * 0.529177))


def _resta_R():
    lo, hi = 0.1, 20.0
    for _ in range(100):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if np.sinh(m) / m < EPS else (lo, m)
    return 0.5 * (lo + hi) / RESTA_QTF


RESTA_R = _resta_R()


DFT_EPS_FILE = os.path.join(HERE, '..', 'results', 'eps_si_gpaw_k24_nb32_ec60.json')
DFT_QMAX = 1.0
LEB26 = (2 / 7, 16 / 35, 9 / 35)                    # weights of the [100], [110], [111] directions (6, 12, 8 points)
# With a fourth direction, [211], the cubic-invariant basis 1, s4, s6, s4^2 (s4 = x^4+y^4+z^4, s6 = x^2 y^2 z^2) spans
# every cubic harmonic up to l = 8, and the exact sphere average of 1/eps is this combination of the four directions.
# Lebedev-26 integrates l <= 7 only; its error is (4/105) x the s4^2 coefficient: 0.25 % at q = 0.3, 0.74 % at 0.5 1/A.
L8W = (6 / 35, 8 / 35, -3 / 35, 24 / 35)            # [100], [110], [111], [211]
_DFT = {}


def dft_eps_fit(fn=None, qmax=DFT_QMAX):
    """{'100'|'110'|'111'|'211': (q, g)} interpolation nodes of each direction, and the rescaling factor of eps - 1."""
    import json
    fn = fn or DFT_EPS_FILE
    if fn in _DFT:
        return _DFT[fn]
    d = json.load(open(fn))
    scale = (EPS - 1) / (d['eps0_LFC'] - 1)
    out = {}
    for name, lab in (('X', '100'), ('K', '110'), ('L', '111'), ('M', '211')):
        pts = sorted((p for p in d['points'] if p['direction'] == name and p['q_invA'] <= qmax + 1e-9), key=lambda p: p['q_invA'])
        if len(pts) < 3:
            continue
        q = np.array([p['q_invA'] for p in pts])
        e = 1 + (np.array([p['eps_LFC'] for p in pts]) - 1) * scale
        out[lab] = (q, (1 / (e - 1) - 1 / (EPS - 1)) / q ** 2)
    _DFT[fn] = (out, float(scale))
    return _DFT[fn]


def _eps_dir(q, c):
    from scipy.interpolate import PchipInterpolator
    qn, g = c
    q = np.asarray(q, float)
    y = 1 / (EPS - 1) + PchipInterpolator(qn, g)(np.clip(q, qn[0], qn[-1])) * np.minimum(q, qn[-1]) ** 2
    y = y * np.maximum(q / qn[-1], 1.0) ** 4
    return 1 + 1 / y


def eps_ratio(q):
    """eps_b(q)/EPS (for 'dft' the angular average of the interaction, 1/<1/eps>)."""
    q = np.asarray(q, float)
    if BG_MODEL == 'const':
        return np.ones_like(q)
    if BG_MODEL == 'dft':
        c = dft_eps_fit()[0]
        if '211' in c:
            return 1 / sum(w / _eps_dir(q, c[k]) for w, k in zip(L8W, ('100', '110', '111', '211'))) / EPS
        return 1 / (LEB26[0] / _eps_dir(q, c['100']) + LEB26[1] / _eps_dir(q, c['110']) + LEB26[2] / _eps_dir(q, c['111'])) / EPS
    x = q * RESTA_R
    return (RESTA_QTF ** 2 + q ** 2) / (RESTA_QTF ** 2 * np.sinc(x / np.pi) / EPS + q ** 2) / EPS


# ------------------------------------------------------------------------------------------------ Bloch form factors
# Effective-mass theory puts 1 at every vertex where the Bloch states give <u_k | u_k+q>. FORM_FACTORS = True multiplies the
# electron response of each valley by F_c(q) = 1/(1 + a_l q_l^2 + a_t q_t^2) (q_l, q_t: along / across that valley's axis) and
# the hole response by F_v(q) = 1/(1 + a_v q^2 + b_v q^4) (angular average; Lorentzian beyond q = 0.3 1/A), all from DFT
# (bloch_overlap.py; F_c loses its weight to the valence bands through the k.p mixing that makes mt light, F_v to the
# conduction bands). The exchange integrand is weighted by F_c the same way. The pair is taken centred on the band extremum.
FORM_FACTORS = False
BLOCH_FILE = os.path.join(HERE, '..', 'results', 'bloch_overlap.json')
_FF = {}


def form_factor_coeffs():
    """(a_l, a_t, (a_v, b_v, qmax)) in A^2, A^4, 1/A."""
    if not _FF:
        import json
        d = json.load(open(BLOCH_FILE))
        v = d['vb_fit']
        _FF['c'] = (d['cb_fit']['a_l'], d['cb_fit']['a_t'], (v['a_v'], v['b_v'], v['qmax']))
    return _FF['c']


def cb_form(q, om):
    """F_c for |q| = q (nq,) along the directions om (ndir, 3), for the valley axes x, y, z: (nq, ndir, 3)."""
    a_l, a_t, _ = form_factor_coeffs()
    o2 = om[None, :, :] ** 2
    q2 = np.asarray(q, float)[:, None, None] ** 2
    return 1 / (1 + a_l * q2 * o2 + a_t * q2 * (1 - o2))


def vb_form(q):
    a, b, qm = form_factor_coeffs()[2]
    q = np.asarray(q, float)
    y = np.where(q <= qm, a * q ** 2 + b * q ** 4, (a + b * qm ** 2) * q ** 2)
    return 1 / (1 + y)


def vcoul(q):
    """Coulomb interaction 4 pi e^2 / (eps_b(q) q^2), eV A^3."""
    return 4 * np.pi * E2 / (q ** 2 * eps_ratio(q))


# ------------------------------------------------------------------------------------------------ one isotropic valley
class Valley:
    """One spin-degenerate isotropic parabolic band E = c k^2, Fermi-Dirac at (eta, T). Grid-consistent density and response."""

    def __init__(self, eta, T, c=CE, nk=3000):
        self.eta, self.T, self.c, self.kT = eta, T, c, KB * T
        K = np.sqrt((max(eta, 0.0) + 50.0) * self.kT / c)
        self.k = np.linspace(0.0, K, nk)
        self.f = expit(eta - c * self.k ** 2 / self.kT)
        self.n = np.trapezoid(self.k ** 2 * self.f, self.k) / np.pi ** 2           # 1/A^3 (two spins)

    def chi(self, q, nus):
        """chi(q, i nu) (1/(eV A^3), negative), q: (nq,), nus: (nnu,) >= 0. Returns (nq, nnu)."""
        q = np.asarray(q, float); out = np.empty((len(q), len(nus)))
        for j, nu in enumerate(nus):
            out[:, j] = self.chi_static(q) if nu == 0 else self._chi_nu(q, nu)
        return out

    def _chi_nu(self, q, nu):
        k, f, c = self.k[None, :], self.f[None, :], self.c
        a = 2 * c * k * q[:, None]; b = c * q[:, None] ** 2
        x = -4 * a * b / ((a + b) ** 2 + nu ** 2)
        with np.errstate(divide='ignore', invalid='ignore'):
            g = np.where(a > 0, np.log1p(x) / (2 * a), -2 * b / (b ** 2 + nu ** 2))
        return np.trapezoid(k ** 2 * f * g, self.k, axis=1) / np.pi ** 2

    def chi_static(self, q):
        q = np.asarray(q, float)
        return -logint(self.k * self.f, self.k, q / 2) / (2 * np.pi ** 2 * self.c * q)

    def fx(self):
        """Finite-T exchange free energy per volume of this band (eV/A^3), isotropic Coulomb e^2/(eps q^2)."""
        G = logint(self.k * self.f, self.k, self.k)                 # G(k) = int dk' k' f(k') ln|(k + k')/(k - k')|
        return -E2 / (2 * np.pi ** 3) * np.trapezoid(self.k * self.f * G, self.k)


def logint(g, k, x0):
    """int_0^K g(k) ln|(k + x0)/(k - x0)| dk on the uniform grid k (k[0] = 0), for each x0 (array). Log singularity removed
    by subtracting g(x0): int_0^K ln|(k + x)/(k - x)| dk = (K + x) ln(K + x) - (K - x) ln|K - x| - 2 x ln x."""
    x0 = np.atleast_1d(np.asarray(x0, float)); K = k[-1]
    out = np.empty(len(x0))
    xlogx = lambda z: np.where(z > 0, z * np.log(np.where(z > 0, z, 1.0)), 0.0)
    inside = x0 <= K
    xi = x0[inside]
    if len(xi):
        g0 = np.interp(xi, k, g)
        d = np.abs(k[None, :] - xi[:, None])
        with np.errstate(divide='ignore', invalid='ignore'):
            L = np.log((k[None, :] + xi[:, None]) / np.where(d > 0, d, 1.0))
        L = np.where(d > 0, L, 0.0)
        reg = np.trapezoid((g[None, :] - g0[:, None]) * L, k, axis=1)
        ana = xlogx(K + xi) - xlogx(np.abs(K - xi)) - 2 * xlogx(xi)
        out[inside] = reg + g0 * ana
    xo = x0[~inside]
    if len(xo):
        L = np.log((k[None, :] + xo[:, None]) / np.abs(k[None, :] - xo[:, None]))
        out[~inside] = np.trapezoid(g[None, :] * L, k, axis=1)
    return out


def eta_of_density(nv, T, c=CE):
    """Reduced Fermi level of one valley holding nv (1/A^3, both spins), same grid as Valley."""
    lo, hi = -60.0, 400.0
    for _ in range(70):
        m = 0.5 * (lo + hi)
        if Valley(m, T, c, nk=1500).n < nv:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


# ------------------------------------------------------------------------------------------------ grids
def direction_grid(nt=8, nph=8):
    """Gauss-Legendre directions on one octant (cubic symmetry of the 6 valleys), weights normalized to 1."""
    t, wt = np.polynomial.legendre.leggauss(nt); ct = 0.5 * (t + 1); wt = 0.5 * wt          # cos(theta) in (0, 1)
    p, wp = np.polynomial.legendre.leggauss(nph); ph = np.pi / 4 * (p + 1); wp = np.pi / 4 * wp
    C, P = np.meshgrid(ct, ph, indexing='ij'); W = np.outer(wt, wp)
    S = np.sqrt(1 - C ** 2)
    om = np.stack([S * np.cos(P), S * np.sin(P), C], -1).reshape(-1, 3)
    W = W.ravel() / W.sum()
    return om, W


def valley_scale(om, ml=ML, mt=MT):
    """q~/q for the three valley axes x, y, z: (ndir, 3)."""
    md = (ml * mt * mt) ** (1 / 3)
    o2 = om ** 2
    return np.sqrt(md * (o2 / ml + (1 - o2) / mt))


def matsubara(T, n1, nu_max=3000.0, ntail=48):
    """Frequencies and weights so that sum_{n in Z} g(nu_n) ~ sum_j w_j g(nu_j): explicit n = 0..n1, then the midpoint-rule
    integral (1/(2 pi kT)) int dnu from nu_{n1 + 1/2} to nu_max, times 2 for +-n."""
    kT = KB * T; d = 2 * np.pi * kT
    nus = d * np.arange(n1 + 1); w = np.full(n1 + 1, 2.0); w[0] = 1.0
    a = d * (n1 + 0.5)
    x, wx = np.polynomial.legendre.leggauss(ntail)
    la, lb = np.log(a), np.log(nu_max)
    lt = 0.5 * (lb - la) * (x + 1) + la; tt = np.exp(lt)
    wt = 0.5 * (lb - la) * wx * tt * 2 / d
    return np.concatenate([nus, tt]), np.concatenate([w, wt])


# ------------------------------------------------------------------------------------------------ electron gas response
class ElectronGas:
    """6-valley electron gas at total density n (1/A^3) and T: chi_e(q, Omega, i nu) on a radial q grid x directions."""

    def __init__(self, n, T, nus, q, om, nqt=320, nk=3000):
        self.n, self.T, self.kT = n, T, KB * T
        self.nv = n / NV
        self.eta = eta_of_density(self.nv, T)
        self.val = Valley(self.eta, T, nk=nk)
        self.nus, self.q, self.om = nus, q, om
        S = valley_scale(om)                                         # (ndir, 3)
        lq = np.log(q)
        qt = np.exp(np.linspace(lq[0] + np.log(S.min()) - 0.01, lq[-1] + np.log(S.max()) + 0.01, nqt))
        tab = self.val.chi(qt, nus)                                  # (nqt, nnu)
        # interpolate in log q~ for every (q, direction, axis)
        x = (np.log(q[:, None, None] * S[None, :, :]) - np.log(qt[0])) / (np.log(qt[1]) - np.log(qt[0]))
        i0 = np.clip(np.floor(x).astype(int), 0, nqt - 2); t = (x - i0)[..., None]
        chi = (1 - t) * tab[i0] + t * tab[i0 + 1]                    # (nq, ndir, 3, nnu)
        if FORM_FACTORS:
            chi = chi * cb_form(q, om)[..., None]
        self.chi = 2 * chi.sum(axis=2)                               # 2 valleys per axis -> (nq, ndir, nnu)
        self.v = vcoul(q)
        if LFC_FACTOR:                                               # beyond RPA (opt-in, Dec 18): static local-field factor
            # Hubbard exchange hole among NSPEC = 2 x NV electron species (exchange only within one spin and one valley):
            # G(q) = LFC_FACTOR q^2 / (NSPEC (q^2 + kF^2)), kF of one species (isotropic DOS-equivalent). Test-charge screening
            # chi -> chi / (1 + v G chi) (chi < 0 here), used for every term (ring free energy approximately). LFC_FACTOR = 2
            # mimics the correlation part of G (Vashishta-Singwi-type G's are ~2x Hubbard at r_s ~ 1) as a bracket.
            nspec = 2 * NV; kF = (6 * np.pi ** 2 * n / nspec) ** (1 / 3)
            G = LFC_FACTOR * q ** 2 / (nspec * (q ** 2 + kF ** 2))
            self.chi = self.chi / (1 + (self.v * G)[:, None, None] * self.chi)
        self.eps = 1 - self.v[:, None, None] * self.chi
        self.ks = np.sqrt(4 * np.pi * E2 * self.dndmu())             # Thomas-Fermi / Debye wavevector, 1/A

    def dndmu(self, d=1e-3):
        vp, vm = Valley(self.eta + d, self.T, nk=1500), Valley(self.eta - d, self.T, nk=1500)
        return NV * (vp.n - vm.n) / (2 * d * self.kT)


def exchange_total(val, ml=ML, mt=MT, nq=400, nc=64):
    """Exchange free energy per volume of all NV valleys (eV/A^3). With a constant background: NV g_aniso F_x^iso (analytic
    angular kernel). Otherwise via the pair function P(q~) = int d^3k/(2pi)^3 f(k) f(k + q~) of one valley in scaled
    coordinates and the direction-averaged interaction: F_x = -NV int d^3q~/(2pi)^3 <v(q(q~))> P(q~)."""
    if BG_MODEL == 'const' and not FORM_FACTORS:
        return NV * g_aniso(ml, mt) * val.fx()
    md = (ml * mt * mt) ** (1 / 3); A, B = ml / md, mt / md
    k, f = val.k, val.f
    qg = np.linspace(1e-6, 2 * k[-1], nq)
    c, wc = np.polynomial.legendre.leggauss(nc)
    P = np.empty(nq)
    T = val.T
    for i, q in enumerate(qg):
        kk = np.sqrt(k[:, None] ** 2 + q ** 2 + 2 * k[:, None] * q * c[None, :])
        fk = expit(val.eta - val.c * kk ** 2 / (KB * T))
        P[i] = np.trapezoid(k ** 2 * f * (fk @ wc), k) / (4 * np.pi ** 2)
    cc, wcc = np.polynomial.legendre.leggauss(48); cc = 0.5 * (cc + 1); wcc = 0.5 * wcc
    s = np.sqrt(A * cc ** 2 + B * (1 - cc ** 2))
    if FORM_FACTORS:
        a_l, a_t, _ = form_factor_coeffs()
        ff = lambda q: 1 / (1 + a_l * A * q ** 2 * cc ** 2 + a_t * B * q ** 2 * (1 - cc ** 2))
    else:
        ff = lambda q: 1.0
    vav = np.array([np.sum(wcc * vcoul(q * s) * ff(q)) for q in qg])
    return -NV * np.trapezoid(qg ** 2 * vav * P, qg) / (2 * np.pi ** 2)


def radial(q, f):
    """int d^3q/(2pi)^3 f(q) for isotropic f on a log grid q."""
    return np.trapezoid(q ** 3 * f, np.log(q)) / (2 * np.pi ** 2)


def ring_free_energy(eg, wn, W):
    """F_c / V (eV/A^3)."""
    x = -eg.v[:, None, None] * eg.chi                                # -v chi >= 0
    g = np.log1p(x) - x                                              # ln(1 - v chi) + v chi
    g = np.tensordot(g, W, axes=([1], [0]))                          # direction average -> (nq, nnu)
    return 0.5 * eg.kT * radial(eg.q, g @ wn)


def ion_free_energy(eg, W, NI):
    """F_ei / V (eV/A^3) for NI random ionized donors (1/A^3), linear response."""
    inv = np.tensordot(1 / eg.eps[:, :, 0], W, axes=([1], [0]))
    return 0.5 * NI * radial(eg.q, eg.v * (inv - 1))


# ------------------------------------------------------------------------------------------------ minority-hole response
def hole_bands(T, model='kp'):
    """[(mass, label)] for the hole bands used in chi_h. 'kp': HH and LH with the k.p DOS masses at T (warping and the
    spin-orbit non-parabolicity folded in). The split-off pair (48 meV down; 0.2 % of the holes at 135 K, 1.2 % at 300 K) is
    left out. 'single': one band of mass 0.55 (cce_models M_H), no interband overlaps."""
    if model == 'single':
        return [(0.55, 'H')]
    s = hm.band_stats(T)
    return [(s['HH']['mdos'], 'HH'), (s['LH']['mdos'], 'LH')]


def overlap(b, bp, cth2):
    """Spherical-Luttinger overlap, averaged over the initial Kramers pair and summed over the final one."""
    if b == 'SO' or bp == 'SO':
        return np.ones_like(cth2) if b == bp else np.zeros_like(cth2)
    if b == 'H' and bp == 'H':
        return np.ones_like(cth2)
    return (1 + 3 * cth2) / 4 if b == bp else 3 * (1 - cth2) / 4


def chi_hole(q, nus, T, bands, nk=72, nc=48, overlaps=True, nk_static=None):
    """chi_h(q, i nu)/n_h for Boltzmann holes (1/eV), (nq, nnu). Exact in the band model: k integral by Gauss-Legendre per band,
    angular integral with the zero of Delta(c) = E_b(k) - E_b'(k + q) subtracted analytically (handles nu = 0 as a PV).
    The nu = 0 column is done separately on a k mesh split at the log singularities of the PV integrand (where Delta = 0 at
    c = +-1), nk_static nodes per piece."""
    nus = np.asarray(nus, float)
    if np.any(nus == 0) and nk_static is not False:
        out = np.empty((len(q), len(nus)))
        nz = nus > 0
        if nz.any():
            out[:, nz] = chi_hole(q, nus[nz], T, bands, nk, nc, overlaps, nk_static=False)
        out[:, ~nz] = _chi_hole_static(q, T, bands, nc, overlaps, nk_static or 96)[:, None]
        return out
    kT = KB * T
    cg, cw = np.polynomial.legendre.leggauss(nc)
    num = np.zeros((len(q), len(nus))); den = 0.0
    for (m, b) in bands:
        cb = HB2M0 / (2 * m)
        x, wx = np.polynomial.legendre.leggauss(nk)
        kmax = np.sqrt(36 * kT / cb)
        k = 0.5 * kmax * (x + 1); wk = 0.5 * kmax * wx * k ** 2 * np.exp(-cb * k ** 2 / kT)
        den += wk.sum()
        for (mp, bp) in bands:
            if not overlaps and bp != b:
                continue
            cbp = HB2M0 / (2 * mp)
            K = k[None, :, None]; Q = q[:, None, None]; C = cg[None, None, :]
            al = cb * K ** 2 - cbp * (K ** 2 + Q ** 2)                       # Delta = al + be c
            be = -2 * cbp * K * Q
            kq2 = K ** 2 + Q ** 2 + 2 * K * Q * C
            ov = overlap(b, bp, np.clip((K + Q * C) ** 2 / np.maximum(kq2, 1e-300), 0, 1)) if overlaps else 1.0
            c0 = np.clip(-al / be, -1, 1)
            kq20 = K ** 2 + Q ** 2 + 2 * K * Q * c0
            ov0 = overlap(b, bp, np.clip((K + Q * c0) ** 2 / np.maximum(kq20, 1e-300), 0, 1)) if overlaps else 1.0
            D = al + be * C
            for j, nu in enumerate(nus):
                with np.errstate(divide='ignore', invalid='ignore'):
                    reg = np.sum((ov - ov0) * cw * (D / (nu ** 2 + D ** 2) if nu > 0 else np.where(D != 0, 1 / D, 0.0)),
                                 axis=2)
                    lg = np.log1p(4 * al * be / (nu ** 2 + (al - be) ** 2)) / (2 * be)   # int_-1^1 D/(nu^2 + D^2) dc
                ana = (ov0[..., 0] if np.ndim(ov0) else ov0) * lg[..., 0]
                num[:, j] += np.sum((reg + ana) * wk[None, :], axis=1)
    return num / den


def _chi_hole_static(q, T, bands, nc, overlaps, nkp):
    """nu = 0 column of chi_hole, per q: the k range [0, kmax] split at every k where E_b(k) = E_b'(k +- q) (log
    singularities of the PV angular integral), Gauss-Legendre with nkp nodes on each piece."""
    kT = KB * T
    cg, cw = np.polynomial.legendre.leggauss(nc)
    xg, wg = np.polynomial.legendre.leggauss(nkp)
    out = np.zeros(len(q)); den = 0.0
    for (m, b) in bands:
        cb = HB2M0 / (2 * m)
        kmax = np.sqrt(36 * kT / cb)
        x, wx = np.polynomial.legendre.leggauss(200)
        k = 0.5 * kmax * (x + 1)
        den += np.sum(0.5 * kmax * wx * k ** 2 * np.exp(-cb * k ** 2 / kT))
    for iq, qq in enumerate(q):
        tot = 0.0
        for (m, b) in bands:
            cb = HB2M0 / (2 * m); kmax = np.sqrt(36 * kT / cb)
            for (mp, bp) in bands:
                if not overlaps and bp != b:
                    continue
                cbp = HB2M0 / (2 * mp)
                # roots of cb k^2 = cbp (k -+ q)^2  ->  (cb - cbp) k^2 +- 2 cbp q k - cbp q^2 = 0
                br = [0.0, kmax]
                for s_ in (1.0, -1.0):
                    A, Bq, Cq = cb - cbp, s_ * 2 * cbp * qq, -cbp * qq ** 2
                    rts = [-Cq / Bq] if abs(A) < 1e-12 * cb else np.roots([A, Bq, Cq])
                    br += [float(np.real(r)) for r in rts if abs(np.imag(r)) < 1e-12 and 0 < np.real(r) < kmax]
                br = np.unique(br)
                ks_, wk_ = [], []
                for lo, hi in zip(br[:-1], br[1:]):
                    ks_.append(0.5 * (hi - lo) * (xg + 1) + lo); wk_.append(0.5 * (hi - lo) * wg)
                k = np.concatenate(ks_); wk = np.concatenate(wk_) * k ** 2 * np.exp(-cb * k ** 2 / kT)
                K = k[:, None]; C = cg[None, :]
                al = cb * K ** 2 - cbp * (K ** 2 + qq ** 2); be = -2 * cbp * K * qq
                c0 = np.clip(-al / be, -1, 1)
                if overlaps:
                    ov = overlap(b, bp, np.clip((K + qq * C) ** 2 / np.maximum(K ** 2 + qq ** 2 + 2 * K * qq * C, 1e-300), 0, 1))
                    ov0 = overlap(b, bp, np.clip((K + qq * c0) ** 2 / np.maximum(K ** 2 + qq ** 2 + 2 * K * qq * c0, 1e-300),
                                                 0, 1))
                else:
                    ov = ov0 = np.ones_like(al)
                D = al + be * C
                with np.errstate(divide='ignore', invalid='ignore'):
                    reg = np.sum((ov - ov0) * cw * np.where(D != 0, 1 / D, 0.0), axis=1)
                    lg = np.log1p(4 * al * be / (al - be) ** 2)[:, 0] / (2 * be[:, 0])
                tot += np.sum((reg + ov0[:, 0] * lg) * wk)
        out[iq] = tot
    return out / den


def chi_mb_static(q, T, m):
    """Static response per particle of a Maxwell-Boltzmann gas (one parabolic band): -D(xi)/(kT xi), xi = q/(2 k_T)."""
    from scipy.special import dawsn
    kT = KB * T; kTq = np.sqrt(kT / (HB2M0 / (2 * m)))
    xi = q / (2 * kTq)
    return -dawsn(xi) / (kT * xi)


# ------------------------------------------------------------------------------------------------ assembly
Q_GRID = np.logspace(-6, 0.5, 400)                    # 1/A
_CHIH = {}


def chih_table(T, nus, hole_model='kp', overlaps=True):
    key = (T, hole_model, overlaps, len(nus), float(nus[-1]))
    if key not in _CHIH:
        _CHIH[key] = chi_hole(Q_GRID, nus, T, hole_bands(T, hole_model), overlaps=overlaps and hole_model != 'single')
    return _CHIH[key]


def bgn_terms(n_cm3, T, hole_model='kp', overlaps=True, n1=40, dirs=(8, 8), h=0.02, nk=3000, hole_nl=True):
    """All parts (eV) of the band-gap narrowing at free-electron density n_cm3 (cm^-3) = ionized-donor density, and T (K).
    Chemical-potential parts are negative; dEg = -(sum of all parts) is the positive gap shrinkage seen by p0 n0."""
    n = n_cm3 * 1e-24
    q = Q_GRID
    om, W = direction_grid(*dirs)
    nus, wn = matsubara(T, n1)
    kT = KB * T
    F = {}
    for s_ in (-1, 0, 1):
        eg = ElectronGas(n * (1 + s_ * h), T, nus, q, om, nk=nk)
        F[s_] = dict(x=exchange_total(eg.val), c=ring_free_energy(eg, wn, W), ei=ion_free_energy(eg, W, n), eg=eg)
    dn = 2 * h * n
    mu = {k: (F[1][k] - F[-1][k]) / dn for k in ('x', 'c', 'ei')}
    eg = F[0]['eg']
    chih = chih_table(T, nus, hole_model, overlaps)
    if FORM_FACTORS:
        chih = chih * vb_form(q)[:, None]
    inv = np.tensordot(1 / eg.eps, W, axes=([1], [0]))                    # <1/eps>_Omega, (nq, nnu)
    inv2 = np.tensordot(1 / eg.eps[:, :, 0] ** 2, W, axes=([1], [0]))
    ring_h = 0.5 * kT * radial(q, (eg.v[:, None] * chih * (1 - inv)) @ wn)
    ion_h = 0.5 * n * radial(q, eg.v ** 2 * chih[:, 0] * inv2)
    R = hole_ion_ratio(n_cm3, T) if hole_nl else 1.0
    parts = dict(mu_x=mu['x'], mu_c=mu['c'], mu_ei=mu['ei'], h_ring=ring_h, h_ion=ion_h * R)
    out = dict(parts, dEg=-sum(parts.values()), eta=eg.eta, ks=eg.ks, n_cm3=n_cm3, T=T, h_ion_2nd=ion_h, R_hole_ion=R,
               electron=-(mu['x'] + mu['c'] + mu['ei']), hole=-(ring_h + ion_h * R))
    return out


# ------------------------------------------------------------------------------------------------ hole-donor beyond 2nd order
def screened_potential(eg, W, nq=60000):
    """Spherical screened donor potential seen by a hole (repulsive, eV) from the direction-averaged static RPA screening:
    V~(q) = v(q) <1/eps_e(q, 0)>. Returns (V~ function of q, V function of r). V = Yukawa(ks) + FT of the remainder."""
    inv = np.tensordot(1 / eg.eps[:, :, 0], W, axes=([1], [0]))
    lq = np.log(eg.q)
    ks = eg.ks

    def Vq(q):
        return 4 * np.pi * E2 / q ** 2 * np.interp(np.log(q), lq, inv, left=inv[0], right=1.0)

    qmax = 60 * max(ks, 2 * (3 * np.pi ** 2 * eg.nv) ** (1 / 3))
    qq = np.linspace(qmax / nq, qmax, nq)
    dV = Vq(qq) - 4 * np.pi * E2 / (qq ** 2 + ks ** 2)

    def Vr(r):
        r = np.atleast_1d(r)
        out = np.empty(len(r))
        for i0 in range(0, len(r), 200):
            rr = r[i0:i0 + 200]
            out[i0:i0 + 200] = np.trapezoid(qq[None, :] * np.sin(qq[None, :] * rr[:, None]) * dV[None, :], qq, axis=1) \
                / (2 * np.pi ** 2 * rr)
        return E2 * np.exp(-ks * r) / r + out
    return Vq, Vr


def vpm_phases(Vr, c, k, rmax, lmax, scale=1.0):
    """Variable-phase phase shifts delta_l(k) and first-Born phases for U = scale * V / c (c = hbar^2/2m):
    d delta_l/dr = -(U/k) [j^_l(kr) cos delta - n^_l(kr) sin delta]^2, RK4 on a log-then-uniform r grid.
    Returns (delta, delta_born), shape (lmax + 1, nk)."""
    from scipy.special import spherical_jn, spherical_yn
    kmax = k.max()
    r1 = 0.5 / kmax
    rg = np.concatenate([np.geomspace(1e-4, r1, 400)[:-1], np.arange(r1, rmax, 0.08 / kmax)])
    l = np.arange(lmax + 1)[:, None]
    x_on = np.maximum(0.0, l - 3 * np.sqrt(l) - 3)
    d = np.zeros((lmax + 1, len(k))); dB = np.zeros_like(d)
    Ug = scale * Vr(np.concatenate([rg, 0.5 * (rg[1:] + rg[:-1])])) / c
    U0, Um = Ug[:len(rg)], Ug[len(rg):]

    def rb(r):
        x = k[None, :] * r
        on = x > x_on
        xs = np.where(on, x, 1.0)
        jh = np.where(on, xs * spherical_jn(l, xs), 0.0)
        nh = np.where(on, xs * spherical_yn(l, xs), 0.0)
        return jh, nh

    jh0, nh0 = rb(rg[0])
    for i in range(len(rg) - 1):
        h = rg[i + 1] - rg[i]
        jhm, nhm = rb(0.5 * (rg[i] + rg[i + 1])); jh1, nh1 = rb(rg[i + 1])
        f = lambda dd, U, jh, nh: -(U / k[None, :]) * (jh * np.cos(dd) - nh * np.sin(dd)) ** 2
        k1 = f(d, U0[i], jh0, nh0); k2 = f(d + 0.5 * h * k1, Um[i], jhm, nhm)
        k3 = f(d + 0.5 * h * k2, Um[i], jhm, nhm); k4 = f(d + h * k3, U0[i + 1], jh1, nh1)
        d = d + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        dB = dB - h / 6 * (U0[i] * jh0 ** 2 + 4 * Um[i] * jhm ** 2 + U0[i + 1] * jh1 ** 2) / k[None, :]
        jh0, nh0 = jh1, nh1
    return d, dB


def hole_ion_bu(eg, W, T, m, NI, scale=1.0, nkq=36, lmax=None, rmax=None):
    """Hole in the random screened donor potential, first order in NI and ALL orders in V (Beth-Uhlenbeck, no bound states
    for the repulsive hole-donor potential), with the first-order (mean-field) part removed since neutrality cancels it:
        dmu = -NI lambda^3 (2c/pi) int dk k exp(-c k^2/kT) sum_l (2l + 1) (delta_l - delta_l^Born1),
    and the same quantity in second order from linear response (Boltzmann static response, Dawson). One parabolic band of
    mass m. Returns dict(bu, second, ratio)."""
    kT = KB * T; c = HB2M0 / (2 * m)
    Vq, Vr = screened_potential(eg, W)
    x, wx = np.polynomial.legendre.leggauss(nkq)
    kmax = np.sqrt(30 * kT / c)
    k = 0.5 * kmax * (x + 1); wk = 0.5 * kmax * wx
    if rmax is None:
        rmax = 30.0 / eg.ks
    if lmax is None:
        lmax = int(min(260, kmax * 10.0 / eg.ks + 12))
    d, dB = vpm_phases(Vr, c, k, rmax, lmax, scale)
    S = np.sum((2 * np.arange(lmax + 1)[:, None] + 1) * (d - dB), axis=0)
    lam3 = (4 * np.pi * c / kT) ** 1.5
    bu = -NI * lam3 * (2 * c / np.pi) * np.sum(wk * k * np.exp(-c * k ** 2 / kT) * S)
    q = Q_GRID
    second = 0.5 * NI * radial(q, (scale * Vq(q)) ** 2 * chi_mb_static(q, T, m))
    lastl = np.sum((2 * lmax + 1) * np.abs(d[-1] - dB[-1]) * wk * k * np.exp(-c * k ** 2 / kT)) / \
        max(np.sum(wk * k * np.exp(-c * k ** 2 / kT) * np.abs(S)), 1e-300)
    return dict(bu=float(bu), second=float(second), ratio=float(bu / second), lmax=lmax, last_l_frac=float(lastl))


def hole_ion_classical(Vr, T, NI, rmax):
    """Classical limit of the same quantity: -kT NI int d^3r (exp(-V/kT) - 1 + V/kT), and its second order
    -(NI/2kT) int d^3r V^2. Returns (all orders, second order)."""
    kT = KB * T
    r = np.concatenate([np.geomspace(1e-5, 1.0, 2000)[:-1], np.linspace(1.0, rmax, 40000)])
    V = Vr(r); b = V / kT
    g = np.where(b > 1e-4, np.expm1(-np.minimum(b, 700)) + b, 0.5 * b ** 2 - b ** 3 / 6)
    return -kT * NI * 4 * np.pi * np.trapezoid(r ** 2 * g, r), -NI / (2 * kT) * 4 * np.pi * np.trapezoid(r ** 2 * V ** 2, r)


BU_DENS = {135.0: (3e17, 1e18, 3e18, 1e19, 3e19, 1e20, 3e20, 6e20),
           300.0: (3e17, 1e18, 3e18, 1e19, 3e19, 1e20, 3e20)}


def hole_ion_ratio_table(T, refresh=False):
    """Population-weighted all-orders / second-order ratio of the hole-donor term, R(n), from single-band Beth-Uhlenbeck runs
    for the heavy and light hole (k.p DOS masses):  R = sum_b x_b dmu_b^BU / sum_b x_b dmu_b^(2), x_b = Boltzmann
    population of the band. Cached in $DMT_WORK/pcc_fp/bgn_bu_<T>K.json. Returns (n_cm3 array, R array, records)."""
    import json
    work = os.path.expandvars(os.environ.get('DMT_WORK', os.path.join(os.path.expanduser('~'), 'work')))
    path = os.path.join(work, 'pcc_fp', f'bgn_bu_{T:.0f}K.json')
    if os.path.exists(path) and not refresh:
        recs = json.load(open(path))
    else:
        om, W = direction_grid()
        st = hm.band_stats(T)
        xs = dict(HH=st['HH']['frac'], LH=st['LH']['frac'])
        recs = []
        for ncm in BU_DENS.get(T, BU_DENS[135.0] if T < 220 else BU_DENS[300.0]):   # other T: nearest list
            n = ncm * 1e-24
            eg = ElectronGas(n, T, np.array([0.0]), Q_GRID, om)
            rec = dict(n_cm3=ncm, ks=float(eg.ks), eta=float(eg.eta))
            for (m, lab) in hole_bands(T):
                rec[lab] = dict(m=m, x=xs[lab], **hole_ion_bu(eg, W, T, m, n))
            rec['R'] = sum(rec[b]['x'] * rec[b]['bu'] for b in ('HH', 'LH')) / \
                sum(rec[b]['x'] * rec[b]['second'] for b in ('HH', 'LH'))
            recs.append(rec)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        json.dump(recs, open(path, 'w'), indent=1)
    return np.array([r['n_cm3'] for r in recs]), np.array([r['R'] for r in recs]), recs


def hole_ion_ratio(n_cm3, T):
    """R(n) interpolated in log n (held flat outside the computed range, where the hole-donor term is < 3 meV)."""
    nn, R, _ = hole_ion_ratio_table(T)
    return float(np.interp(np.log(n_cm3), np.log(nn), R))


def electron_ion_fumi(eg, W, T, NI, scale=1.0, nkq=40, lmax=None):
    """ESTIMATE of the electron-donor term to all orders in the (attractive) screened donor potential, scattering states of one
    isotropic valley of mass MD (anisotropy ignored), Fumi/Friedel: at fixed n,
        dmu_ei = -NI int dE (-df/dE) NV (2/pi) sum_l (2l + 1) (delta_l - delta_l^Born1) / (dn/dmu),
    first-order (mean-field) part removed. Valid only without donor bound states (flagged by delta_0(k -> 0) > pi/2), i.e. in
    the degenerate range; below the Mott transition the bound states are the neutral donors of the ionization model.
    Returns dict(fumi, bound_state_flag)."""
    kT = KB * T; c = CE
    Vq, Vr = screened_potential(eg, W)
    x, wx = np.polynomial.legendre.leggauss(nkq)
    kmax = np.sqrt((max(eg.eta, 0) + 30) * kT / c)
    k = 0.5 * kmax * (x + 1); wk = 0.5 * kmax * wx
    if lmax is None:
        lmax = int(min(200, kmax * 10.0 / eg.ks + 12))
    d, dB = vpm_phases(Vr, c, k, 30.0 / eg.ks, lmax, -scale)
    S = np.sum((2 * np.arange(lmax + 1)[:, None] + 1) * (d - dB), axis=0)
    E = c * k ** 2
    mf = expit(eg.eta - E / kT) * expit(E / kT - eg.eta) / kT            # -df/dE
    dEdk = 2 * c * k
    avg = np.sum(wk * dEdk * mf * NV * (2 / np.pi) * S)
    return dict(fumi=float(-NI * avg / eg.dndmu()), bound_state_flag=bool(d[0, 0] > np.pi / 2), delta0_kmin=float(d[0, 0]))
