"""OPT-IN non-parabolic conduction band for the RPA band-gap narrowing of bgn_rpa.py. Nothing in bgn_rpa.py is changed; this
module re-uses all of it and swaps only the electron dispersion. Driver: run_bgn_nonpar.py -> results/bgn_rpa_nonpar*.json.

Why. At n = 1e20 cm^-3 the electrons fill each valley ~70-115 meV deep (plus a thermal tail of several kT at 300 K), where the
Si conduction band is no longer parabolic: the density-of-states (DOS) mass of one valley from DFT (np_bands.py: volume of
E(k) < E counted along rays through the direct PBE valley box of calc/nc_dft.py) rises from m_d at the bottom by ~2 % at 40
meV, ~6 % at 100 meV and ~20-35 % above the X point (137 meV above the minimum, where the valley meets its mirror across the
zone face and the two lowest bands anticross off the X-W lines).

Representation (and why this one). Each valley keeps the Herring-Vogt (HV) scaled coordinates of bgn_rpa (k~ = k sqrt(m_d/m_i)
with the SAME band-bottom masses ML, MT), and the parabola E = CE k~^2 is replaced by the DOS-equivalent isotropic dispersion
    CE k~^2 = P(E) = E s_rel(E),
i.e. k~(E) is the radius of the sphere (in HV coordinates) holding the same number of states as the true valley below E,
s_rel = the first-principles shape relative to the band bottom (np_bands.py -> results/bgn_np_bands.json). Default ('dft/table'):
P is a monotone piecewise-cubic interpolation of E s_rel(E) at knots 0, 40, ..., 400 meV of the direct-DFT shape (reproduces the
DFT valley DOS to < 1 %, test_bgn_nonpar.py), continued linearly (parabolic with the local mass) above 0.40 eV. The textbook
alternative is one Kane alpha, E (1 + alpha E) = hbar^2 k~^2 / 2 m_d ('dft/kane': alpha = 0.82/eV on 20-150 meV; it misses the
step at X: -3 % in N(E) at 150 meV, -9 % at 200 meV), run as a variant. Choices and their consequences:
  * Source: the direct-DFT box, not the 18-function Wannier model. Both agree in the absolute DOS mass to < 1 % from 100 to
    200 meV, but the Wannier model has a ~0.2-0.5 meV interpolation artifact at the transverse band bottom (E(dk_t) not
    quadratic below dk_t ~ 0.02 1/A), which removes ~8 % of its states at 20 meV and so distorts any shape referred to the
    band bottom (its Kane fit on 20-150 meV gives alpha = 1.23/eV with s0 = 0.91). 'wannier18/kane' is run as a variant.
  * The DOS, and with it eta0(n, T), dn/dmu (Thomas-Fermi/Debye screening), the occupation f(E(k)) and the thermal smearing,
    are those of the real valley (to the accuracy of the table).
  * One alpha cannot describe all directions: along the valley axis the band stays parabolic to within ~1 % up to X (toward X,
    alpha_l+ ~ -0.06/eV), alpha_l- ~ 0.7/eV toward Gamma; across it alpha_t ~ 0.3/eV along <010> but ~1.9/eV along <011> (the
    k_y k_z warping of the two-band k.p model of the X valley). The isotropic DOS-equivalent map keeps the average and drops
    this warping. What is lost is only the SHAPE of the Fermi surface at fixed volume: exactly nothing for the T = 0 exchange
    of an isotropic gas (so mu_x here changes only through the thermal smearing), second order in the warping amplitude for
    the real one, and a redistribution of chi_e(q) over directions at q ~ 2 k_F (caveat; not estimated here).
  * Band-bottom masses are NOT changed (s0 = s(E -> 0) of the source is divided out), so only the non-parabolicity enters;
    with P(E) = E every function here reproduces bgn_rpa to numerical precision (test_bgn_nonpar.py: < 1e-5 meV in dEg).
  * Bloch form factors, valence screening eps_b(q), Coulomb kernel, hole bands, Matsubara and direction grids: as bgn_rpa.

Consistent use of the dispersion. (i) eta0 at given n,T: n = sum over 6 valleys of int k~^2 f(E(k~)) dk~ / pi^2. (ii) Lindhard
response of one valley at imaginary frequency, the k-sum with the real energies, angular integral done analytically: with
u = |k~ + q~|, u du = P'(E) dE / (2 CE),
    chi(q, i nu) = (1/pi^2) int dk k^2 f(E_k) g(k),  g = int_{-1}^{1} dc D/(nu^2 + D^2),  D = E_k - E(u)
                 = -(1/(2 k q CE)) sum_segments sum_j p_j int_{x_a}^{x_b} x^(j+1)/(nu^2 + x^2) dx,
x = E - E_k, P'(E_k + x) = sum_j p_j x^j (exact polynomial expansion on each segment of P), limits E(|k - q|), E(k + q). For
nu = 0 the principal value has a log singularity at k = q/2 (E(|k - q|) = E_k), removed by subtracting G(k) ln|k - q/2| and
integrating that part analytically (as bgn_rpa.logint does for the parabola). (iii) Exchange: depends on the occupations
f(E(k~)) in k~ space only (bgn_rpa.Valley.fx and the pair route of exchange_total with the real energies). (iv) Ring sum,
electron-donor term and the minority-hole terms use eps_e = 1 - v chi_e built from (ii), so they follow automatically.
(v) The hole-donor all-orders ratio R(n) (Beth-Uhlenbeck table of bgn_rpa) is taken from the parabolic cache: R multiplies a
second-order term that IS recomputed with the non-parabolic eps_e; the change of R itself is a higher-order effect (caveat).

Device-model consistency: p0 = Nv exp(-(Eg0 - dEg)/kT) / exp(eta0), so ln p0 moves by d(dEg)/kT - d(eta0); with more states
per valley, eta0 at given n is LOWER, which raises p0 independently of dEg. Both are reported by run_bgn_nonpar.py.

Units: eV, Angstrom. Research only.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
from scipy.special import expit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bgn_rpa as B  # noqa: E402

BANDS_FILE = os.path.join(HERE, '..', 'results', 'bgn_np_bands.json')
EC_DEFAULT = 0.40
NSER = 6                                  # terms of the small-x/nu series
SER_RATIO = 0.05                          # use the series when max|x| < SER_RATIO * nu


# ------------------------------------------------------------------------------------------------ dispersion
class Dispersion:
    """CE k~^2 = P(E): piecewise polynomial in E (segments (lo, hi, ascending coefficients in absolute E)), P(0) = 0,
    P'(0) = 1, strictly increasing. Built from coefficients (Kane / polynomial) or from a table of the shape s_rel(E) at
    knots (monotone piecewise-cubic Hermite interpolation of P = E s_rel, PCHIP slopes with P'(0) = 1, continued linearly
    above the last knot)."""

    def __init__(self, a=(0.0, 0.0, 0.0), ec=EC_DEFAULT, c=None, label='', segs=None):
        PP = np.polynomial.polynomial
        self.c = B.CE if c is None else c
        self.label = label
        if segs is not None:
            self.a = ()
            self.segs = segs
            self.parabolic = False
            self.ec = segs[-1][0]
        else:
            self.a = tuple(float(x) for x in a)
            p0 = np.array([0.0, 1.0] + list(self.a))
            while len(p0) > 2 and p0[-1] == 0.0:
                p0 = p0[:-1]
            self.parabolic = len(p0) == 2
            if self.parabolic or ec is None:
                self.segs = [(0.0, np.inf, p0)]
            else:
                pe, dpe = PP.polyval(ec, p0), PP.polyval(ec, PP.polyder(p0))
                self.segs = [(0.0, ec, p0), (ec, np.inf, np.array([pe - dpe * ec, dpe]))]
            self.ec = ec
        self.knots = np.array([sg[0] for sg in self.segs])
        self.Pknots = np.array([PP.polyval(sg[0], sg[2]) for sg in self.segs])
        for lo, hi, cf in self.segs:
            e = np.linspace(lo, min(hi, 50.0), 4001)
            if np.any(PP.polyval(e, PP.polyder(cf)) <= 0):
                raise ValueError(f'P not monotonic on [{lo}, {hi}] ({label})')

    @classmethod
    def from_table(cls, knots, s_rel, label='table'):
        from scipy.interpolate import PchipInterpolator, CubicHermiteSpline
        knots = np.asarray(knots, float); Pk = knots * np.asarray(s_rel, float)
        d = PchipInterpolator(knots, Pk).derivative()(knots)
        d[0] = 1.0                                                           # parabolic at the band bottom
        H = CubicHermiteSpline(knots, Pk, d)
        segs = []
        PP = np.polynomial.polynomial
        for i in range(len(knots) - 1):
            loc = H.c[::-1, i]                                               # ascending in (E - knot_i)
            cf = np.zeros(4)
            for m, cm in enumerate(loc):                                     # expand c_m (E - x0)^m
                cf[:m + 1] += cm * PP.polypow([-knots[i], 1.0], m)
            segs.append((float(knots[i]), float(knots[i + 1]), cf))
        segs.append((float(knots[-1]), np.inf, np.array([Pk[-1] - d[-1] * knots[-1], d[-1]])))
        return cls(segs=segs, label=label)

    @classmethod
    def from_fit(cls, source='dft', fit='table', fn=BANDS_FILE):
        d = json.load(open(fn))[source]['fits'][fit]
        if fit == 'table':
            return cls.from_table(d['knots'], d['s_rel'], label=f'{source}/table')
        ec = EC_DEFAULT if fit == 'poly' else None
        return cls(tuple(d['a']), ec=ec, label=f'{source}/{fit}')

    def _eval(self, E, der):
        E = np.asarray(E, float)
        out = np.empty_like(E)
        PP = np.polynomial.polynomial
        for lo, hi, cf in self.segs:
            m = (E >= lo) & (E < hi)
            if np.any(m):
                c = cf
                for _ in range(der):
                    c = PP.polyder(c)
                out[m] = PP.polyval(E[m], c)
        return out

    def P(self, E):
        return self._eval(E, 0)

    def dP(self, E):
        return self._eval(E, 1)

    def E_of_k(self, k):
        """Energy at |k~| = k (array), by inverting P (closed form for the parabola and Kane, Newton per segment otherwise)."""
        PP = np.polynomial.polynomial
        T = self.c * np.asarray(k, float) ** 2
        if self.parabolic:
            return T
        cf0 = self.segs[0][2]
        if len(self.segs) == 1 and len(cf0) == 3:                            # Kane, stable root
            return 2 * T / (1 + np.sqrt(1 + 4 * cf0[2] * T))
        shape = T.shape
        T = T.ravel()
        out = np.empty_like(T)
        iseg = np.clip(np.searchsorted(self.Pknots, T, side='right') - 1, 0, len(self.segs) - 1)
        for si, (lo, hi, cf) in enumerate(self.segs):
            m = iseg == si
            if not np.any(m):
                continue
            t = T[m]
            if len(cf) == 2:
                out[m] = (t - cf[0]) / cf[1]
                continue
            d1 = PP.polyder(cf)
            if np.isfinite(hi):                                              # start on the chord, stay in the segment
                p_lo, p_hi = PP.polyval(lo, cf), PP.polyval(hi, cf)
                e = lo + (t - p_lo) * (hi - lo) / (p_hi - p_lo)
            else:
                e = t.copy()
            for it in range(80):
                de = (PP.polyval(e, cf) - t) / PP.polyval(e, d1)
                e = e - de
                if np.isfinite(hi):
                    e = np.clip(e, lo, hi)
                else:
                    e = np.maximum(e, lo)
                if np.all(np.abs(de) <= 4e-16 * np.maximum(np.abs(e), 1e-300)):
                    break
            out[m] = e
        return out.reshape(shape)

    def dEdk(self, k):
        E = self.E_of_k(k)
        return 2 * self.c * np.asarray(k, float) / self.dP(E)


DISP_PAR = Dispersion((0.0, 0.0, 0.0))


def default_dispersion():
    """From the environment: BGN_NPSRC (dft | wannier18 | wannier8; default dft), BGN_NPFIT (table | kane | kane_s0fixed |
    poly; default table)."""
    return Dispersion.from_fit(os.environ.get('BGN_NPSRC', 'dft'), os.environ.get('BGN_NPFIT', 'table'))


# ------------------------------------------------------------------------------------------------ angular integral
def _K(m, xa, xb, nu):
    """int_{xa}^{xb} x^m / (nu^2 + x^2) dx for m = 1..4 (arrays; nu scalar >= 0). nu = 0: principal value (m = 1)."""
    if nu == 0:
        if m == 1:
            with np.errstate(divide='ignore'):
                return np.log(np.abs(xb)) - np.log(np.abs(xa))
        return (xb ** (m - 1) - xa ** (m - 1)) / (m - 1)
    raise RuntimeError('use _Kall for nu > 0')


def _Kall(xa, xb, nu, mmax):
    """[None, K_1, ..., K_mmax] for nu > 0: closed forms, and the series sum_j (-1)^j x^(m+2j+1)/((m+2j+1) nu^(2j+2))
    where max(|xa|, |xb|) < SER_RATIO nu (the closed forms of K_2.. cancel there)."""
    K = [None] * (mmax + 1)
    dx = xb - xa
    K[1] = 0.5 * np.log1p(dx * (xb + xa) / (nu ** 2 + xa ** 2))            # (1/2) ln((nu^2 + xb^2)/(nu^2 + xa^2))
    if mmax < 2:
        return K
    small = np.maximum(np.abs(xa), np.abs(xb)) < SER_RATIO * nu
    big = ~small
    for m in range(2, mmax + 1):
        K[m] = np.empty_like(xa)
    if np.any(big):
        a, b, d = xa[big], xb[big], dx[big]
        K2 = d - nu * np.arctan2(d * nu, nu ** 2 + a * b)                    # atan(b/nu) - atan(a/nu), any signs
        K[2][big] = K2
        if mmax >= 3:
            K[3][big] = 0.5 * (b * b - a * a) - nu ** 2 * K[1][big]
        if mmax >= 4:
            K[4][big] = (b ** 3 - a ** 3) / 3 - nu ** 2 * K2
    if np.any(small):
        a, b = xa[small], xb[small]
        a2, b2 = a * a, b * b
        ta, tb = a2 * a, b2 * b                                              # x^(m+1) for m = 2
        for m in range(2, mmax + 1):
            sa, sb = ta.copy(), tb.copy()
            acc = np.zeros_like(a)
            inv = 1.0 / nu ** 2
            for jj in range(NSER):
                acc += (inv / (m + 2 * jj + 1)) * (sb - sa) * (-1) ** jj
                sa *= a2; sb *= b2; inv /= nu ** 2
            K[m][small] = acc
            ta, tb = ta * a, tb * b
    return K


def _seg_coeffs(cf, Ek):
    """p_j(E_k) = P^(j+1)(E_k)/j!, j = 0..deg-1, for one segment polynomial cf."""
    P = np.polynomial.polynomial
    out = []
    d = P.polyder(cf)
    fact = 1.0
    for j in range(len(cf) - 1):
        out.append(P.polyval(Ek, d) / fact)
        d = P.polyder(d)
        fact *= (j + 1)
    return out


# ------------------------------------------------------------------------------------------------ one valley
class NPValley(B.Valley):
    """One spin-degenerate valley with the isotropic (HV) dispersion CE k~^2 = P(E), Fermi-Dirac at (eta, T). Same k grid
    construction, density, exchange (inherited fx: depends only on f(k)) as bgn_rpa.Valley."""

    def __init__(self, eta, T, disp=None, nk=3000):
        self.disp = disp or default_dispersion()
        self.eta, self.T, self.c, self.kT = eta, T, self.disp.c, B.KB * T
        Etop = (max(eta, 0.0) + 50.0) * self.kT
        K = np.sqrt(float(self.disp.P(np.array([Etop]))[0]) / self.c)
        self.k = np.linspace(0.0, K, nk)
        self.E = self.disp.E_of_k(self.k)
        self.f = expit(eta - self.E / self.kT)
        self.n = np.trapezoid(self.k ** 2 * self.f, self.k) / np.pi ** 2

    # ---- response
    def _limits(self, q):
        k = self.k[None, :]; qq = np.asarray(q, float)[:, None]
        Ek = np.broadcast_to(self.E[None, :], (len(q), len(self.k)))
        Elo = self.disp.E_of_k(np.abs(k - qq) * np.ones_like(Ek))
        Ehi = self.disp.E_of_k((k + qq) * np.ones_like(Ek))
        return Ek, Elo, Ehi

    def _pieces(self, Ek, Elo, Ehi):
        """Per segment: flat indices of the (q, k) pairs whose [E_lo, E_hi] overlaps it, the clipped limits x_a < x_b
        (relative to E_k) and the expansion coefficients p_j(E_k) of that segment's P'."""
        out = []
        Ekf, Elf, Ehf = Ek.ravel(), Elo.ravel(), Ehi.ravel()
        for lo, hi, cf in self.disp.segs:
            a = np.clip(Elf, lo, hi) - Ekf; b = np.clip(Ehf, lo, hi) - Ekf
            idx = np.nonzero(b > a)[0]
            if len(idx):
                out.append((idx, a[idx], b[idx], _seg_coeffs(cf, Ekf[idx])))
        return out

    @staticmethod
    def _g_sum(shape, pieces, nu):
        """-sum_seg sum_j p_j int_{x_a}^{x_b} x^(j+1)/(nu^2 + x^2) dx, (nq, nk). nu = 0: principal value."""
        tot = np.zeros(int(np.prod(shape)))
        for idx, a, b, pj in pieces:
            mmax = len(pj)
            if nu > 0:
                K = _Kall(a, b, nu, mmax)
                s = sum(pj[j] * K[j + 1] for j in range(mmax))
            else:
                with np.errstate(divide='ignore', invalid='ignore'):
                    s = pj[0] * (np.log(np.abs(b)) - np.log(np.abs(a)))
                    s = np.where(np.isfinite(s), s, 0.0)                      # x_a = 0 exactly: handled by the subtraction
                for j in range(1, mmax):
                    s = s + pj[j] * _K(j + 1, a, b, 0.0)
            tot[idx] -= s                                                    # idx unique within a segment
        return tot.reshape(shape)

    def chi(self, q, nus):
        """chi(q, i nu) (1/(eV A^3), negative), q: (nq,), nus: (nnu,) >= 0. Returns (nq, nnu)."""
        q = np.asarray(q, float)
        out = np.empty((len(q), len(nus)))
        ch = 32
        for i0 in range(0, len(q), ch):
            qq = q[i0:i0 + ch]
            Ek, Elo, Ehi = self._limits(qq)
            pieces = self._pieces(Ek, Elo, Ehi)
            with np.errstate(divide='ignore', invalid='ignore'):
                pref = np.where(self.k[None, :] > 0, 1.0 / (2 * self.k[None, :] * qq[:, None] * self.c), 0.0)
            w = self.k ** 2 * self.f
            for j, nu in enumerate(nus):
                if nu == 0:
                    out[i0:i0 + ch, j] = self._chi_static_block(qq, Ek, pieces, pref)
                else:
                    g = pref * self._g_sum(Ek.shape, pieces, nu)
                    out[i0:i0 + ch, j] = np.trapezoid(w[None, :] * g, self.k, axis=1) / np.pi ** 2
        return out

    def _chi_nu(self, q, nu):
        return self.chi(q, [nu])[:, 0]

    def chi_static(self, q):
        return self.chi(q, [0.0])[:, 0]

    def _chi_static_block(self, q, Ek, pieces, pref):
        """nu = 0: integrand = smooth + G(k) ln|k - q/2|, G = k f P'(E_k) / (2 q CE); the log part by subtraction."""
        k = self.k
        g = pref * self._g_sum(Ek.shape, pieces, 0.0)                           # contains +P' ln|E_lo - E_k| / (2kqCE)
        integ = k[None, :] ** 2 * self.f[None, :] * g
        x0 = q / 2
        p0 = self.disp.dP(self.E)[None, :]
        G = k[None, :] * self.f[None, :] * p0 / (2 * q[:, None] * self.c)
        d = np.abs(k[None, :] - x0[:, None])
        with np.errstate(divide='ignore', invalid='ignore'):
            Ld = np.where(d > 0, np.log(d), 0.0)
        # at a node exactly at k = q/2 the total integrand's log is replaced by its regular limit
        at = d == 0
        if np.any(at):
            ii, jj = np.nonzero(at)
            kk = k[jj]
            lim = np.log(2 * self.disp.dEdk(kk))                                 # ln|E_lo - E_k|/(k - q/2) -> ln 2E'(q/2)
            integ[ii, jj] = G[ii, jj] * lim
        smooth = integ - G * Ld
        K = k[-1]
        out = np.empty(len(q))
        for i, x in enumerate(x0):
            Gi = G[i]
            if x < K:
                G0 = np.interp(x, k, Gi)
                reg = np.trapezoid((Gi - G0) * Ld[i], k)
                ana = (K - x) * np.log(K - x) - K + (x * np.log(x) if x > 0 else 0.0)   # int_0^K ln|k - x| dk
                out[i] = np.trapezoid(smooth[i], k) + reg + G0 * ana
            else:
                out[i] = np.trapezoid(smooth[i] + Gi * Ld[i], k)
        return out / np.pi ** 2


def eta_of_density_np(nv, T, disp=None):
    """Reduced Fermi level of one valley holding nv (1/A^3, both spins), same grid as NPValley (cf. bgn_rpa.eta_of_density)."""
    disp = disp or default_dispersion()
    lo, hi = -60.0, 400.0
    for _ in range(70):
        m = 0.5 * (lo + hi)
        if NPValley(m, T, disp, nk=1500).n < nv:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


# ------------------------------------------------------------------------------------------------ electron gas
class NPElectronGas(B.ElectronGas):
    """bgn_rpa.ElectronGas with NPValley (same interpolation in log q~, form factors, LFC option, eps_e, ks)."""

    def __init__(self, n, T, nus, q, om, nqt=320, nk=3000, disp=None):
        self.disp = disp or default_dispersion()
        self.n, self.T, self.kT = n, T, B.KB * T
        self.nv = n / B.NV
        self.eta = eta_of_density_np(self.nv, T, self.disp)
        self.val = NPValley(self.eta, T, self.disp, nk=nk)
        self.nus, self.q, self.om = nus, q, om
        S = B.valley_scale(om)
        lq = np.log(q)
        qt = np.exp(np.linspace(lq[0] + np.log(S.min()) - 0.01, lq[-1] + np.log(S.max()) + 0.01, nqt))
        tab = self.val.chi(qt, nus)
        x = (np.log(q[:, None, None] * S[None, :, :]) - np.log(qt[0])) / (np.log(qt[1]) - np.log(qt[0]))
        i0 = np.clip(np.floor(x).astype(int), 0, nqt - 2); t = (x - i0)[..., None]
        chi = (1 - t) * tab[i0] + t * tab[i0 + 1]
        if B.FORM_FACTORS:
            chi = chi * B.cb_form(q, om)[..., None]
        self.chi = 2 * chi.sum(axis=2)
        self.v = B.vcoul(q)
        if B.LFC_FACTOR:
            nspec = 2 * B.NV; kF = (6 * np.pi ** 2 * n / nspec) ** (1 / 3)
            G = B.LFC_FACTOR * q ** 2 / (nspec * (q ** 2 + kF ** 2))
            self.chi = self.chi / (1 + (self.v * G)[:, None, None] * self.chi)
        self.eps = 1 - self.v[:, None, None] * self.chi
        self.ks = np.sqrt(4 * np.pi * B.E2 * self.dndmu())

    def dndmu(self, d=1e-3):
        vp, vm = NPValley(self.eta + d, self.T, self.disp, nk=1500), NPValley(self.eta - d, self.T, self.disp, nk=1500)
        return B.NV * (vp.n - vm.n) / (2 * d * self.kT)


def exchange_total_np(val, ml=B.ML, mt=B.MT, nq=400, nc=64):
    """bgn_rpa.exchange_total for an NPValley (the pair route re-evaluates f at k + q with the real energies)."""
    if B.BG_MODEL == 'const' and not B.FORM_FACTORS:
        return B.NV * B.g_aniso(ml, mt) * val.fx()
    md = (ml * mt * mt) ** (1 / 3); A, Bm = ml / md, mt / md
    k, f = val.k, val.f
    qg = np.linspace(1e-6, 2 * k[-1], nq)
    c, wc = np.polynomial.legendre.leggauss(nc)
    P = np.empty(nq)
    for i, q in enumerate(qg):
        kk = np.sqrt(k[:, None] ** 2 + q ** 2 + 2 * k[:, None] * q * c[None, :])
        fk = expit(val.eta - val.disp.E_of_k(kk) / (B.KB * val.T))
        P[i] = np.trapezoid(k ** 2 * f * (fk @ wc), k) / (4 * np.pi ** 2)
    cc, wcc = np.polynomial.legendre.leggauss(48); cc = 0.5 * (cc + 1); wcc = 0.5 * wcc
    s = np.sqrt(A * cc ** 2 + Bm * (1 - cc ** 2))
    if B.FORM_FACTORS:
        a_l, a_t, _ = B.form_factor_coeffs()
        ff = lambda q: 1 / (1 + a_l * A * q ** 2 * cc ** 2 + a_t * Bm * q ** 2 * (1 - cc ** 2))
    else:
        ff = lambda q: 1.0
    vav = np.array([np.sum(wcc * B.vcoul(q * s) * ff(q)) for q in qg])
    return -B.NV * np.trapezoid(qg ** 2 * vav * P, qg) / (2 * np.pi ** 2)


def bgn_terms_np(n_cm3, T, disp=None, hole_model='kp', overlaps=True, n1=40, dirs=(8, 8), h=0.02, nk=3000, hole_nl=True):
    """bgn_rpa.bgn_terms with the non-parabolic electron gas. Same keys; eta is the non-interacting eta0 of the NON-parabolic
    gas. The hole-donor all-orders ratio R comes from bgn_rpa's (parabolic) Beth-Uhlenbeck table."""
    disp = disp or default_dispersion()
    n = n_cm3 * 1e-24
    q = B.Q_GRID
    om, W = B.direction_grid(*dirs)
    nus, wn = B.matsubara(T, n1)
    kT = B.KB * T
    F = {}
    for s_ in (-1, 0, 1):
        eg = NPElectronGas(n * (1 + s_ * h), T, nus, q, om, nk=nk, disp=disp)
        F[s_] = dict(x=exchange_total_np(eg.val), c=B.ring_free_energy(eg, wn, W), ei=B.ion_free_energy(eg, W, n), eg=eg)
    dn = 2 * h * n
    mu = {k: (F[1][k] - F[-1][k]) / dn for k in ('x', 'c', 'ei')}
    eg = F[0]['eg']
    chih = B.chih_table(T, nus, hole_model, overlaps)
    if B.FORM_FACTORS:
        chih = chih * B.vb_form(q)[:, None]
    inv = np.tensordot(1 / eg.eps, W, axes=([1], [0]))
    inv2 = np.tensordot(1 / eg.eps[:, :, 0] ** 2, W, axes=([1], [0]))
    ring_h = 0.5 * kT * B.radial(q, (eg.v[:, None] * chih * (1 - inv)) @ wn)
    ion_h = 0.5 * n * B.radial(q, eg.v ** 2 * chih[:, 0] * inv2)
    R = B.hole_ion_ratio(n_cm3, T) if hole_nl else 1.0
    parts = dict(mu_x=mu['x'], mu_c=mu['c'], mu_ei=mu['ei'], h_ring=ring_h, h_ion=ion_h * R)
    return dict(parts, dEg=-sum(parts.values()), eta=eg.eta, ks=eg.ks, n_cm3=n_cm3, T=T, h_ion_2nd=ion_h, R_hole_ion=R,
                electron=-(mu['x'] + mu['c'] + mu['ei']), hole=-(ring_h + ion_h * R), dispersion=disp.label, a=list(disp.a),
                ec=disp.ec)
