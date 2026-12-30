#!/usr/bin/env python
"""Doping dependence of the electron-phonon (Fan) renormalization of the Si band gap, n-type, degenerate electrons.

Question: does the e-ph renormalization of the gap change when the conduction band holds a degenerate electron gas, and does
that change differ between 20 K and 300 K?  delta_eph(n, T) = [E_CBM - E_VBM]_eph(n, T) - [same](n = 0, T); positive = the gap
is LARGER (less narrowed) in the doped crystal.

Self-energy (static, on-shell, real part; Giustino RMP 89, 015003 (2017), eq. 146, with occupations):
    Sigma_nk = sum_{m,nu} int dq/Omega_BZ |g_mn,nu(k,q)|^2 [ (N + 1 - f_m,k+q) R(e_nk - e_m,k+q - w)
                                                          + (N + f_m,k+q)     R(e_nk - e_m,k+q + w) ],
    R(x) = Re 1/(x + i eta) = x / (x^2 + eta^2)   (principal value for eta -> 0),
g = EPW's g (|g| = |<m k+q| dV_q,nu |n k>| sqrt(hbar / 2 w)), N = Bose(w, T), f = Fermi-Dirac(E_F(n, T), T) for conduction
states, f = 1 for valence states (minority holes neglected). n = CBM state at the +x valley minimum (average over a degenerate
set if any; none is found: the Delta_1 minimum is non-degenerate) and the 3-fold VBM at Gamma (averaged over the 3 states).
The rigid-ion Debye-Waller term contains no electron occupations: it drops out of the Pauli-blocking change exactly, and it is
left unchanged by the free-carrier screening (see the caveat on the acoustic sum rule below).

Two doping-dependent parts:
 1. Pauli blocking (PB): Sigma(f) - Sigma(f = 0) = sum_{m in CB} f_m |g|^2 [R(e - e_m + w) - R(e - e_m - w)]. N cancels:
    PB depends on T only through f (Fermi smearing, E_F(T)). k' = k + q is sampled on a midpoint grid inside a box around each
    of the six occupied pockets, sized to E_c - E_CBM <= max(E_F, 0) + 10 kT (x 1.15 in k), the +-x boxes clipped at the X plane
    (the X face splits the +x and -x pockets, exactly as auger/direct_eeh.electron_pool does; both lowest conduction bands are
    kept in each half-box). Weight = cell volume / Omega_BZ. Split by valley class (intravalley / g-type -x / f-type +-y, +-z).
 2. Free-carrier screening of the coupling. eps_e(q) = 1 - v(q) chi_e(q, T), v = 4 pi e^2 / (eps_b q^2), eps_b = 11.7,
    chi_e = static finite-T Lindhard function of the 6-valley gas (bgn/bgn_rpa.py: Valley.chi_static in Herring-Vogt scaled
    coordinates, anisotropic m_l = 0.94, m_t = 0.1915, summed over the 6 valleys; the gas of the project's BGN calculation).
    Two treatments are reported:
    (a) 'naive'  : |g|^2 -> |g|^2 / eps_e(q)^2 for every band m and mode (as asked);
                   dSigma_scr = sum (1/eps^2 - 1) |g|^2 [Fan bracket with the doped f].
    (b) 'hartree': only the macroscopic potential that the free electrons actually build up is screened. A phonon (q, nu) shifts
                   the band edge of valley v by h_v(q, nu) (the intravalley deformation-potential coupling); the electrons
                   respond with dn = -chi_v (h_v + V_H), and the Hartree potential V_H = -(1 - 1/eps) h_bar,
                   h_bar = (1/6) sum_v h_v (all valleys equally populated), acts on EVERY band:
                       g_mn -> g_mn - (1 - 1/eps(q)) h_bar(q, nu) S_mn(k, q),   S_mn = <u_m,k+q | u_n,k>.
                   h_v = g_m'n / S_m'n at the valley minimum k_v, n = lowest conduction band, m' = the band at k_v + q with the
                   largest overlap (intraband; a projection <S|g>/<S|S> over all bands is WRONG: the O(1) interband
                   rigid-translation part of g times the O(q) interband overlaps contaminates it). S in the Wannier-centre
                   approximation S = U(k+q)^+ diag(exp(i q.r_a)) U(k). The h_v reproduce the Herring-Vogt pattern
                   (deformation_potentials(): Xi_d, Xi_u). Everything is gauge invariant. For a single valley this
                   is g/eps; for 6 valleys only the valley average (the dilatation part Xi_d + Xi_u/3 for LA) is screened,
                   the shear part (repopulation between valleys, no net charge) is not. Interband terms with S_mn -> 0 (the
                   rigid-translation part of the acoustic coupling, which the Debye-Waller term cancels) are left unscreened:
                   this respects the acoustic sum rule. Optical modes: h_v(optical) -> 0 at small q for the Delta_1 valleys, so
                   free electrons do not screen the optical deformation potential of the valence band.
    Screening acts at small q only; q is sampled on a dense sphere |q| < R (composite Gauss-Legendre in |q|, Gauss-Legendre in
    cos(theta), uniform phi) plus a scrambled Sobol set over the rest of the zone (q folded to its shortest image for eps).
    Reported split: acoustic (3 lowest modes) / optical, intraband (m in the edge manifold) / interband, and |q| bins.
    The screening part depends on T through N (Bose), f and chi(T); PB through f only.

Gap from auger/ctn_points.txt (narrowed many-body gap at n, T; T < 100 K: the 100 K row + Varshni(T) - Varshni(100 K)); it only
enters valence-conduction denominators. E_F: auger/direct_eeh.solve_ef on the project's electron pool (auger/direct_eeh
.electron_pool, Fermi-Dirac, both lowest conduction bands, 6 valleys x 2 spins) with the EPW model's bands, as in
auger/phonon_auger.py. Bands/phonons/g: auger/epw_wannier.EPWModel (via auger/phonon_auger.AugerModel, build=False); the k-sums
of g are pre-contracted at the fixed edge k points, so g(k, q) for a batch of q costs one small matrix product.

Approximations / caveats (see README.md): Fan sum restricted to the Wannier bands of the model (8 or 18; no Sternheimer upper
bands; matters for the absolute Fan value, not for PB or the small-q screening change); static screening (phonon energies vs
the plasma energy: hbar w_p = 0.21 eV at 1e20, 0.07 eV at 1e19, so optical phonons are not in the static limit at 1e19);
phonon frequencies not renormalized by the carriers (no Kohn anomaly / plasmon-phonon coupling); intervalley (large q) density
response of the gas ignored; S_mn in the Wannier-centre approximation; no impurity (donor) disorder.

Run (8 cores, see README.md for the full production command):
    python eph_doping/eph_doping_shift.py --model si12 --nproc 8 --level prod --out ../results/eph_doping_si12.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, 'auger'))
sys.path.insert(0, os.path.join(ROOT, 'bgn'))
from phonon_auger import AugerModel, NV  # noqa: E402
from direct_eeh import KB, fermi, electron_pool, solve_ef, dn_dmu  # noqa: E402
from epw_wannier import RY_EV, BOHR_A  # noqa: E402
import bgn_rpa as BR  # noqa: E402

E2 = 14.39964                      # e^2, eV A
EPSB = 11.7
MODELS = {'si12': '$DMT_WORK/pcc_fp/epw_si12', 'hot18': '~/work/dmt_fppcc/pcc_fp/epw_si_hot_link'}
PXY = np.array([[0, 1., 0], [1, 0, 0], [0, 0, 1]])
PXZ = np.array([[0, 0, 1.], [0, 1, 0], [1, 0, 0]])
VALLEYS = [('+x', np.eye(3)), ('-x', -np.eye(3)), ('+y', PXY), ('-y', -PXY), ('+z', PXZ), ('-z', -PXZ)]
VCLASS = [0, 1, 2, 2, 2, 2]        # relative to the +x CBM: intravalley, g-type (opposite), f-type (perpendicular)
QUANTS = ['fan_int', 'pb', 'fan_dop', 'scr_naive', 'scr_hart']
NQ = len(QUANTS)
QBINS = [0.0, 0.05, 0.1, 0.2, 0.3]  # |q| bin lower edges (1/A) inside the sphere; last bin = outside the sphere
NBIN = len(QBINS) + 1
WMIN_RY = 1e-7                      # modes softer than this (acoustic at q -> 0) are skipped: g -> 0 there


# ------------------------------------------------------------------------------------------------------------ gap, E_F
def varshni(T):
    """Intrinsic Si gap (eV), Thurmond (1975)."""
    return 1.17 - 4.73e-4 * T ** 2 / (T + 636.0)


def load_ctn(path=os.path.join(ROOT, 'auger', 'ctn_points.txt')):
    rows = np.loadtxt(path)
    return {(float(T), float(n)): float(e) for T, n, e in rows}


def gap(n, T, ctn):
    """Narrowed gap used for the scissor. n = 0 -> Varshni(T). log-n interpolation between the table densities; T clamped to
    [100, 300] K with the Varshni T dependence outside."""
    if n <= 0:
        return varshni(T)
    Ts = sorted({k[0] for k in ctn}); ns = sorted({k[1] for k in ctn})
    Tc = min(max(T, Ts[0]), Ts[-1])
    T0 = max(t for t in Ts if t <= Tc); T1 = min(t for t in Ts if t >= Tc)
    def at_T(t):
        ln = np.log10(np.clip(n, ns[0], ns[-1]))
        return float(np.interp(ln, np.log10(ns), [ctn[(t, x)] for x in ns]))
    e = at_T(T0) if T1 == T0 else at_T(T0) + (Tc - T0) / (T1 - T0) * (at_T(T1) - at_T(T0))
    return e + varshni(T) - varshni(Tc)


# ------------------------------------------------------------------------------------------------------------ the model
class Model:
    """Batched bands, phonons and g(k_t, q) at a few fixed edge points k_t (cartesian 1/A), EPW gauge."""

    def __init__(self, wdir, tag, cache_dir, eg_ref=1.17):
        t0 = time.time()
        self.tag = tag
        self.AM = AugerModel(os.path.expanduser(os.path.expandvars(wdir)), eg_ref, build=False)
        m = self.m = self.AM.m
        self.nb, self.nm = m.nbnd, m.nmodes
        # phonons: A[R, mu, nu] = rdw / ndegen / sqrt(M M)
        A = np.zeros((m.nrr_q, self.nm, self.nm), complex)
        for na in range(m.nat):
            for nb in range(m.nat):
                nd = m.ndegen_q[:, na, nb]
                blk = np.transpose(m.rdw[3 * na:3 * na + 3, 3 * nb:3 * nb + 3, :], (2, 0, 1))
                A[:, 3 * na:3 * na + 3, 3 * nb:3 * nb + 3] = np.where(nd[:, None, None] > 0, blk / np.maximum(nd, 1)[:, None, None],
                                                                     0.0) / np.sqrt(m.mass[na] * m.mass[nb])
        self.Aph = A.reshape(m.nrr_q, -1)
        self.isqm = 1.0 / np.sqrt(m.mass[m.mode_atom])
        self.centres = m.w_centers * m.alat * BOHR_A                            # Wannier centres, cartesian A
        self.bz = abs(np.linalg.det(self.AM.bvec))                              # Omega_BZ, 1/A^3
        self.X = self.AM.tpa                                                    # |Gamma X|, 1/A
        self.kmin = self.AM.kmin.copy()
        e0, _ = self.eig(np.zeros((1, 3)))
        self.ecbm_raw = float(self.eig(self.kmin[None])[0][0, NV])
        # edge targets: VBM (Gamma, bands 1-3) and the lowest conduction band at the six valley minima
        self.targets = {}
        self._add_target('VBM', np.zeros(3), 'v')
        for name, R in VALLEYS:
            self._add_target('c' + name, self.kmin @ R.T, 'c')
        self._build_T(cache_dir)
        self.setup_s = time.time() - t0

    def _add_target(self, name, k, kind):
        e, U = self.eig(k[None])
        e, U = e[0], U[0]
        if kind == 'v':
            J = [j for j in range(NV) if abs(e[j] - e[NV - 1]) < 1e-3]
        else:
            J = [j for j in range(NV, self.nb) if abs(e[j] - e[NV]) < 1e-3]
        self.targets[name] = dict(k=np.asarray(k, float), J=J, U=U[:, J], e=float(np.mean(e[J])), kind=kind,
                                  kc=self.AM.cryst(k[None])[0])

    def _build_T(self, cache_dir):
        """T_t[Rg, mu, a, j] = sum_{Rk, b} epmatwp[Rg, mu, Rk, b, a] e^{2 pi i k.Rk}/ndegen_k U_t[b, j] / ndegen_g[a, Rg, atom]."""
        m = self.m
        key = hashlib.md5(json.dumps({n: [list(map(float, t['kc'])), t['J']] for n, t in self.targets.items()}).encode()
                          + open(os.path.join(m.wdir, 'epwdata.fmt'), 'rb').read(4096)).hexdigest()[:10]
        os.makedirs(cache_dir, exist_ok=True)
        path = os.path.join(cache_dir, f'T_{self.tag}_{key}.npz')
        names = list(self.targets)
        if os.path.exists(path):
            z = np.load(path)
            for n in names:
                self.targets[n]['T'] = z[n]
            return
        cfs = {}
        for n in names:
            cfs[n] = np.transpose(m._cfac_k(self.targets[n]['kc']), (0, 2, 1))   # (Rk, b, a)
        Ts = {n: np.zeros((m.nrr_g, self.nm, self.nb, len(self.targets[n]['J'])), complex) for n in names}
        for ig in range(m.nrr_g):
            blk = np.array(m.epmatwp[ig])                                          # (mu, Rk, b, a)
            nd = m.ndegen_g[:, ig, :]                                              # (a, atom)
            scale = np.where(nd > 0, 1.0 / np.maximum(nd, 1), 0.0)[:, m.mode_atom].T   # (mu, a)
            for n in names:
                s = np.einsum('mrba,rba->mba', blk, cfs[n], optimize=True)          # sum over Rk
                Ts[n][ig] = np.einsum('mba,bj->maj', s, self.targets[n]['U']) * scale[:, :, None]
        np.savez(path, **Ts)
        for n in names:
            self.targets[n]['T'] = Ts[n]

    # ---- batched pieces
    def eig(self, k):
        kc = self.AM.cryst(k)
        ph = np.exp(2j * np.pi * kc @ self.m.irvec_k.T)
        H = (ph @ self.AM.Ar).reshape(-1, self.nb, self.nb)
        H = 0.5 * (H + np.conj(np.transpose(H, (0, 2, 1))))
        e, U = np.linalg.eigh(H)
        return e * RY_EV - self.AM.evbm, U                                         # eV above the (raw) VBM, unscissored

    def eigv(self, k):
        """eig plus band velocities dE/dk (eV A), (nq, nb, 3), from dH/dk = sum_R i R e^{ik.R} H(R)."""
        kc = self.AM.cryst(k)
        ph = np.exp(2j * np.pi * kc @ self.m.irvec_k.T)
        H = (ph @ self.AM.Ar).reshape(-1, self.nb, self.nb)
        H = 0.5 * (H + np.conj(np.transpose(H, (0, 2, 1))))
        e, U = np.linalg.eigh(H)
        Rc = self.m.irvec_k @ self.m.at * self.m.alat * BOHR_A                     # lattice vectors, cartesian A
        v = np.empty(e.shape + (3,))
        for al in range(3):
            dH = ((ph * (1j * Rc[:, al])[None, :]) @ self.AM.Ar).reshape(-1, self.nb, self.nb)
            dH = 0.5 * (dH + np.conj(np.transpose(dH, (0, 2, 1))))
            v[:, :, al] = np.real(np.einsum('qam,qab,qbm->qm', np.conj(U), dH, U, optimize=True)) * RY_EV
        return e * RY_EV - self.AM.evbm, U, v

    def phon(self, q):
        qc = self.AM.cryst(q)
        ph = np.exp(2j * np.pi * qc @ self.m.irvec_q.T)
        D = (ph @ self.Aph).reshape(-1, self.nm, self.nm)
        D = 0.5 * (D + np.conj(np.transpose(D, (0, 2, 1))))
        w2, e = np.linalg.eigh(D)
        wRy = np.sqrt(np.abs(w2))
        return wRy, e * self.isqm[None, :, None]

    def g(self, tname, q, Ukq, u, wRy):
        """g[q, m, j, nu] in eV (EPW's g incl. 1/sqrt(2 w)) for the edge states j of target tname."""
        t = self.targets[tname]
        qc = self.AM.cryst(q)
        ph = np.exp(2j * np.pi * qc @ self.m.irvec_g.T)                           # (nq, Rg)
        nj = len(t['J'])
        gW = (ph @ t['T'].reshape(self.m.nrr_g, -1)).reshape(len(q), self.nm, self.nb, nj)   # (q, mu, a, j)
        gb = np.einsum('qam,qMaj->qmjM', np.conj(Ukq), gW, optimize=True)
        gn = np.einsum('qmjM,qMn->qmjn', gb, u, optimize=True)
        fac = np.where(wRy > WMIN_RY, 1.0 / np.sqrt(2 * np.maximum(wRy, WMIN_RY)), 0.0)
        return gn * fac[:, None, None, :] * RY_EV

    def overlap(self, tname, q, Ukq):
        t = self.targets[tname]
        ph = np.exp(1j * q @ self.centres.T)                                       # (nq, a)
        return np.einsum('qam,qa,aj->qmj', np.conj(Ukq), ph, t['U'], optimize=True)

    def masses(self, h=0.01):
        hb2m = 7.619964
        def mm(d, kc, band):
            e = self.eig(np.array([kc - h * d, kc, kc + h * d]))[0][:, band]
            return hb2m / ((e[0] - 2 * e[1] + e[2]) / h ** 2)
        return dict(ml=mm(np.array([1., 0, 0]), self.kmin, NV), mt=mm(np.array([0, 1., 0]), self.kmin, NV))


# ------------------------------------------------------------------------------------------------------------ combos
def make_combos(M, dens, temps, ctn, npool, seed, chi_mode):
    """(n, T) combinations: E_F (project solve_ef on the project electron pool), gap, Lindhard table."""
    rng = np.random.default_rng(seed)
    ke, Ee, vole = electron_pool(M.AM, npool, 0.30, 0.16, rng)
    Ee = Ee - M.AM.eg                                                               # relative to the CBM (scissor-free)
    out = []
    for T in temps:
        for n in dens:
            kT = KB * T
            c = dict(n=float(n), T=float(T), kT=kT, eg=gap(n, T, ctn))
            if n > 0:
                ef, nchk = solve_ef(Ee, vole, n, T)
                c.update(ef_rel=float(ef), n_pool=float(nchk), dndmu_model=float(dn_dmu(Ee, vole, ef, T)))
                nv = n * 1e-24 / BR.NV
                eta = BR.eta_of_density(nv, T)
                val = BR.Valley(eta, T)
                qt = np.logspace(-5, 1.5, 700)
                chit = val.chi_static(qt)                                           # per valley, both spins, negative
                c['dndmu_gas'] = float(-BR.NV * chit[0])
                scale = c['dndmu_model'] / c['dndmu_gas'] if chi_mode == 'model' else 1.0
                c['chi_scale'] = scale
                c['chi_tab'] = (np.log(qt), chit * scale)
                c['kTF'] = float(np.sqrt(4 * np.pi * E2 / EPSB * c['dndmu_gas'] * scale))
            else:
                c.update(ef_rel=-np.inf, n_pool=0.0, chi_tab=None, kTF=0.0)
            out.append(c)
    return out


def eps_e(c, q):
    """Static eps_e(q) of the 6-valley gas for cartesian q (nq, 3), 1/A. eps = 1 - v chi (chi < 0)."""
    if c['chi_tab'] is None:
        return np.ones(len(q))
    lq, ct = c['chi_tab']
    qn = np.maximum(np.linalg.norm(q, axis=1), 1e-12)
    o2 = (q / qn[:, None]) ** 2
    chi = np.zeros(len(q))
    for ax in range(3):
        qt = qn * np.sqrt(BR.MD * (o2[:, ax] / BR.ML + (1 - o2[:, ax]) / BR.MT))
        chi += 2 * np.interp(np.log(np.maximum(qt, np.exp(lq[0]))), lq, ct, right=0.0)
    return 1 - 4 * np.pi * E2 / (EPSB * qn ** 2) * chi


# ------------------------------------------------------------------------------------------------------------ kernel
_M = None
_C = None
_OPT = None


def _rbar(x, W, eta):
    """Re 1/(x + i eta) averaged over x uniform in [x - W/2, x + W/2] (adaptive cell broadening; W -> 0: plain)."""
    if W is None:
        return x / (x ** 2 + eta ** 2)
    Wc = np.maximum(W, 1e-7)
    a, b = x - 0.5 * Wc, x + 0.5 * Wc
    avg = (np.log(b ** 2 + eta ** 2) - np.log(a ** 2 + eta ** 2)) / (2 * Wc)
    return np.where(W > 1e-6, avg, x / (x ** 2 + eta ** 2))


def _fbar(x, W, kT):
    """Fermi function 1/(1+e^{x/kT}) averaged over x uniform in [x - W/2, x + W/2]."""
    if W is None:
        return fermi(x / kT)
    Wc = np.maximum(W, 1e-9)
    avg = kT / Wc * (np.logaddexp(0.0, -(x - 0.5 * Wc) / kT) - np.logaddexp(0.0, -(x + 0.5 * Wc) / kT))
    return np.where(W > 1e-6 * kT, avg, fermi(x / kT))


def _accumulate(res, ci, eta_list, A, Bh, Ch, em, et, w, wq, binq, intra, c, qeps, kind, Wm=None):
    """Add the weighted sums of one batch and one target for combo c into res[ci] (neta, NQ, 2, 2, NBIN).
    Wm (nq, nb): energy spread of band m across the grid cell (pocket grid only): the denominators and f are cell averages."""
    nq, nb, nm = A.shape
    kT = c['kT']
    dsc = c['eg'] - (_M.ecbm_raw)                                     # scissor for this gap
    e_m = em.copy(); e_m[:, NV:] += dsc
    e_t = et + (dsc if kind == 'c' else 0.0)
    D = e_t - e_m                                                      # (nq, nb)
    N = 1.0 / np.expm1(np.maximum(w, 1e-9) / kT)                       # (nq, nm)
    N = np.where(w > 1e-9, N, 0.0)
    f0 = np.zeros(nb); f0[:NV] = 1.0
    if np.isfinite(c['ef_rel']):
        fc = _fbar(em[:, NV:] - _M.ecbm_raw - c['ef_rel'], None if Wm is None else Wm[:, NV:], kT)
    else:
        fc = np.zeros((nq, nb - NV))
    fcf = np.zeros((nq, nb)); fcf[:, NV:] = fc
    if qeps is not None:
        ep = eps_e(c, qeps)
        s_naive = 1.0 / ep ** 2 - 1.0
        cc = 1.0 - 1.0 / ep
    else:
        s_naive = np.zeros(nq); cc = np.zeros(nq)
    onehot = np.zeros((nq, NBIN)); onehot[np.arange(nq), binq] = wq
    ac = np.zeros(nm, bool); ac[:3] = True
    for ie, eta in enumerate(eta_list):
        Dm = D[:, :, None] - w[:, None, :]
        Dp = D[:, :, None] + w[:, None, :]
        Wb = None if Wm is None else Wm[:, :, None]
        Rm = _rbar(Dm, Wb, eta)
        Rp = _rbar(Dp, Wb, eta)
        Fint = (N[:, None, :] + 1 - f0[None, :, None]) * Rm + (N[:, None, :] + f0[None, :, None]) * Rp
        P = fcf[:, :, None] * (Rp - Rm)
        Fdop = Fint + P
        terms = [A * Fint, A * P, A * Fdop, s_naive[:, None, None] * A * Fdop]
        if Bh is not None:
            terms.append((-2 * cc[:, None, None] * Bh + (cc ** 2)[:, None, None] * Ch) * Fdop)
        else:
            terms.append(np.zeros_like(A))
        for iq, X in enumerate(terms):
            Y = np.einsum('qmn,qb->mnb', X, onehot, optimize=True)          # (nb, nm, NBIN)
            for ib, bm in enumerate((intra, ~intra)):
                for im, mm in enumerate((ac, ~ac)):
                    res[ci, ie, iq, im, ib] += Y[bm][:, mm].sum((0, 1))


def eval_batch(task):
    """task: dict(q (or kp), wq, bins, targets, combos, hart, kind). Returns {target: res array}."""
    M, opt = _M, _OPT
    ncomb, neta = len(_C), len(opt['etas'])
    out = {}
    combos = task['combos']
    need_h = task.get('hart', False)
    hbar = None
    if need_h:
        q = task['q']
        wRy, u = M.phon(q)
        hs = []
        for name, _ in VALLEYS:
            tn = 'c' + name
            ekq, Ukq = M.eig(M.targets[tn]['k'][None] + q)
            gv = M.g(tn, q, Ukq, u, wRy)[:, :, 0, :]                                  # (q, m, nu)
            S = M.overlap(tn, q, Ukq)[:, :, 0]                                        # (q, m)
            ms = np.argmax(np.abs(S), axis=1)                                         # band continuously connected to n
            ar = np.arange(len(q))
            hs.append(gv[ar, ms, :] / S[ar, ms][:, None])
        hbar = np.mean(hs, axis=0)                                                    # (q, nu)
    Wm = None
    if 'kp' in task and task.get('adaptive', False):
        ekp, Ukp, vkp = M.eigv(task['kp'])
        a_ = (vkp @ task['R']) * task['h'][None, None, :]                             # spread along the 3 cell edges
        Wm = np.sqrt(np.sum(a_ ** 2, axis=2))                                         # uniform width with the same variance
    for tn in task['targets']:
        t = M.targets[tn]
        if 'kp' in task:                                                              # pocket grid: q = k' - k_t
            q = task['kp'] - t['k'][None]
            wRy, u = M.phon(q)
        else:
            q = task['q']
            if not need_h:
                wRy, u = M.phon(q)
        ekq, Ukq = M.eig(t['k'][None] + q)
        g = M.g(tn, q, Ukq, u, wRy)                                                   # (q, m, j, nu)
        A = np.mean(np.abs(g) ** 2, axis=2)
        Bh = Ch = None
        if need_h:
            S = M.overlap(tn, q, Ukq)                                                 # (q, m, j)
            Sh = S[:, :, :, None] * hbar[:, None, None, :]
            Bh = np.mean(np.real(np.conj(g) * Sh), axis=2)
            Ch = np.mean(np.abs(Sh) ** 2, axis=2)
        intra = np.zeros(M.nb, bool)                                                 # m in the edge manifold
        intra[t['J'] if t['kind'] == 'v' else [NV]] = True
        res = np.zeros((ncomb, neta, NQ, 2, 2, NBIN))
        w = wRy * RY_EV
        qeps = task['q_eps'] if 'q_eps' in task else q
        for ci in combos:
            _accumulate(res, ci, opt['etas'], A, Bh, Ch, ekq, t['e'], w, task['wq'], task['bins'], intra, _C[ci],
                        qeps if task.get('screen', True) else None, t['kind'], Wm)
        out[tn] = res
    return out


def run_tasks(tasks, nproc):
    tot = {}
    if nproc > 1:
        with Pool(nproc) as p:
            it = p.imap_unordered(eval_batch, tasks, chunksize=1)
            for r in it:
                for k, v in r.items():
                    tot[k] = tot.get(k, 0) + v
    else:
        for t in tasks:
            for k, v in eval_batch(t).items():
                tot[k] = tot.get(k, 0) + v
    return tot


# ------------------------------------------------------------------------------------------------------------ grids
def pocket_axes(M, ecut):
    """k distances from kmin (+x valley) where E_c - E_CBM = ecut: towards Gamma, towards X (capped at X), transverse."""
    def reach(k0, d, kmax):
        lo, hi = 0.0, kmax
        if M.eig(k0[None] + hi * d[None])[0][0, NV] - M.ecbm_raw < ecut:
            return kmax
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            e = M.eig(k0[None] + mid * d[None])[0][0, NV] - M.ecbm_raw
            lo, hi = (mid, hi) if e < ecut else (lo, mid)
        return hi
    aG = reach(M.kmin, np.array([-1., 0, 0]), M.kmin[0])
    aX = M.X - M.kmin[0]
    # transverse half-width: the largest reach along y and along the diagonal (y = z) over x from the Gamma side to X
    at = 0.0
    for x in np.linspace(M.kmin[0] - aG, M.X, 7):
        if x <= 0:
            continue
        k0 = np.array([x, 0.0, 0.0])
        if M.eig(k0[None])[0][0, NV] - M.ecbm_raw >= ecut:
            continue
        at = max(at, reach(k0, np.array([0, 1., 0]), 0.8), reach(k0, np.array([0, 1., 1.]) / np.sqrt(2), 0.8) / np.sqrt(2))
    return aG, aX, at


def pocket_tasks(M, c, nt, nl, batch, safety=1.15, adaptive=True):
    """Midpoint grid in the +x half-box, rotated to all six valleys; returns tasks and the grid density check."""
    ecut = max(c['ef_rel'], 0.0) + 10 * c['kT']
    aG, aX, at = pocket_axes(M, ecut)
    x0 = M.kmin[0] - safety * aG
    x1 = min(M.kmin[0] + safety * aX, M.X) if aX < np.inf else M.X
    x1 = min(x1, M.X)
    at *= safety
    xs = x0 + (np.arange(nl) + 0.5) * (x1 - x0) / nl
    ys = -at + (np.arange(nt) + 0.5) * 2 * at / nt
    G = np.stack(np.meshgrid(xs, ys, ys, indexing='ij'), -1).reshape(-1, 3)
    dV = (x1 - x0) / nl * (2 * at / nt) ** 2
    wq = np.full(len(G), dV / M.bz)
    # density on this grid (same integral as solve_ef: 2 spins x 6 valleys)
    e = np.concatenate([M.eig(G[i:i + 20000])[0][:, NV:] for i in range(0, len(G), 20000)]) - M.ecbm_raw
    f = fermi((e - c['ef_rel']) / c['kT'])
    n_grid = 12 * dV * f.sum() / (2 * np.pi) ** 3 * 1e24
    edge = np.zeros(len(G), bool)
    gi = np.stack(np.meshgrid(np.arange(nl), np.arange(nt), np.arange(nt), indexing='ij'), -1).reshape(-1, 3)
    edge = (gi[:, 0] == 0) | (gi[:, 1] == 0) | (gi[:, 1] == nt - 1) | (gi[:, 2] == 0) | (gi[:, 2] == nt - 1)
    fedge = float(f.sum(1)[edge].max() / max(f.sum(1).max(), 1e-300))
    tasks = []
    for iv, (name, R) in enumerate(VALLEYS):
        kp = G @ R.T
        for s in range(0, len(G), batch):
            tasks.append(dict(kp=kp[s:s + batch], wq=wq[s:s + batch], bins=np.full(len(kp[s:s + batch]), VCLASS[iv]),
                              targets=['VBM', 'c+x'], screen=False, adaptive=adaptive, R=R,
                              h=np.array([(x1 - x0) / nl, 2 * at / nt, 2 * at / nt])))
    info = dict(ecut=ecut, box=[float(x0), float(x1), float(at)], npts_per_valley=len(G), n_grid=float(n_grid),
                edge_weight=fedge)
    return tasks, info


def comp_gl(a, b, npan, nper=8):
    x, w = np.polynomial.legendre.leggauss(nper)
    edges = np.linspace(a, b, npan + 1)
    xs, ws = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        xs.append(0.5 * (hi - lo) * (x + 1) + lo); ws.append(0.5 * (hi - lo) * w)
    return np.concatenate(xs), np.concatenate(ws)


def sphere_tasks(M, R, npan, nth, nph, batch, hart=True):
    r, wr = comp_gl(0.0, R, npan)
    ct, wt = np.polynomial.legendre.leggauss(nth)
    ph = (np.arange(nph) + 0.5) * 2 * np.pi / nph
    st = np.sqrt(1 - ct ** 2)
    dirs = np.stack([np.outer(st, np.cos(ph)), np.outer(st, np.sin(ph)), np.outer(ct, np.ones(nph))], -1).reshape(-1, 3)
    wd = np.outer(wt, np.full(nph, 2 * np.pi / nph)).ravel()
    q = (r[:, None, None] * dirs[None]).reshape(-1, 3)
    wq = (wr[:, None] * r[:, None] ** 2 * wd[None]).ravel() / M.bz
    qn = np.repeat(r, len(dirs))
    bins = np.searchsorted(QBINS, qn, side='right') - 1
    tasks = []
    for s in range(0, len(q), batch):
        tasks.append(dict(q=q[s:s + batch], wq=wq[s:s + batch], bins=bins[s:s + batch], targets=['VBM', 'c+x'],
                          hart=hart))
    return tasks, dict(npts=len(q), nr=len(r), ndir=len(dirs))


def fold(M, q):
    """Shortest image q + G (cartesian)."""
    qc = M.AM.cryst(q)
    qc = qc - np.round(qc)
    best = qc @ M.AM.bvec
    bn = np.linalg.norm(best, axis=1)
    for s in np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1], indexing='ij')).reshape(3, -1).T:
        cand = (qc + s) @ M.AM.bvec
        cn = np.linalg.norm(cand, axis=1)
        b = cn < bn
        best[b], bn[b] = cand[b], cn[b]
    return best


def outer_tasks(M, R, m_log2, batch, seed):
    from scipy.stats import qmc
    s = qmc.Sobol(3, scramble=True, seed=seed).random_base2(m_log2)
    q = fold(M, (s - 0.5) @ M.AM.bvec)
    qn = np.linalg.norm(q, axis=1)
    keep = qn >= R
    wq = np.full(len(q), 1.0 / len(q))[keep]
    q = q[keep]
    tasks = []
    for st in range(0, len(q), batch):
        tasks.append(dict(q=q[st:st + batch], wq=wq[st:st + batch], bins=np.full(len(q[st:st + batch]), NBIN - 1),
                          targets=['VBM', 'c+x'], hart=False))
    return tasks, dict(npts=int(2 ** m_log2), kept=int(keep.sum()))


# ------------------------------------------------------------------------------------------------------------ driver
LEVELS = {
    # pocket (nt, nl), sphere (R, panels, ntheta, nphi), outer log2 N
    'smoke': dict(pocket=[(12, 16), (20, 28)], sphere=[(0.4, 12, 10, 20), (0.4, 20, 14, 28)], outer=[12]),
    'test': dict(pocket=[(16, 24), (24, 36)], sphere=[(0.4, 16, 12, 24), (0.4, 24, 16, 32)], outer=[13]),
    'prod': dict(pocket=[(16, 24), (24, 36), (36, 54), (48, 72)],
                 sphere=[(0.4, 24, 16, 32), (0.4, 40, 24, 48), (0.6, 60, 24, 48)], outer=[15, 17]),
}


def summarize(res, combos, etas):
    """res[target]: (ncomb, neta, NQ, mode 2, band 2, NBIN) -> nested dict in meV."""
    out = {}
    for tn, arr in res.items():
        d = {}
        for ci, c in enumerate(combos):
            key = f"n={c['n']:.3g}|T={c['T']:g}"
            d[key] = {}
            for ie, eta in enumerate(etas):
                e = {}
                for iq, qn in enumerate(QUANTS):
                    a = arr[ci, ie, iq] * 1e3
                    e[qn] = dict(total=float(a.sum()), acoustic=float(a[0].sum()), optical=float(a[1].sum()),
                                 intra=float(a[:, 0].sum()), inter=float(a[:, 1].sum()),
                                 ac_intra=float(a[0, 0].sum()), ac_inter=float(a[0, 1].sum()),
                                 op_intra=float(a[1, 0].sum()), op_inter=float(a[1, 1].sum()),
                                 bins=[float(x) for x in a.sum((0, 1))],
                                 bins_ac=[float(x) for x in a[0].sum(0)], bins_op=[float(x) for x in a[1].sum(0)])
                d[key][f'eta={eta * 1e3:g}meV'] = e
        out[tn] = d
    return out


def ckpt_load(path, fp):
    if os.path.exists(path):
        z = json.load(open(path))
        if z.get('fp') == fp:
            return z['done']
    return {}


def ckpt_save(path, fp, done):
    json.dump(dict(fp=fp, done=done), open(path + '.tmp', 'w'))
    os.replace(path + '.tmp', path)


def pack(res):
    return {k: v.tolist() for k, v in res.items()}


def unpack(d):
    return {k: np.array(v) for k, v in d.items()}


def run(a):
    global _M, _C, _OPT
    t0 = time.time()
    M = Model(MODELS.get(a.model, a.model), a.model, os.path.join(HERE, 'cache'))
    print(f'[{a.model}] model ready in {M.setup_s:.0f} s: nb {M.nb}, Eg(DFT) {M.AM.eg_dft:.4f} eV, kmin {M.kmin[0] / M.X:.4f} X, '
          f'masses {M.masses()}, targets ' + ', '.join(f"{n}:{t['J']}" for n, t in M.targets.items()), flush=True)
    dens = [float(x) for x in a.dens.split(',')]
    temps = [float(x) for x in a.temps.split(',')]
    etas = [float(x) * 1e-3 for x in a.etas.split(',')]
    ctn = load_ctn()
    combos = make_combos(M, [0.0] + dens, temps, ctn, a.npool, a.seed, a.chi)
    if a.eps_one:                                                       # test (c): eps_e -> 1
        for c in combos:
            c['chi_tab'] = None
    _M, _C, _OPT = M, combos, dict(etas=etas)
    for c in combos:
        print(f"  n={c['n']:.3g} T={c['T']:g}: Eg {c['eg']:.4f} eV, E_F-E_CBM {1e3 * c['ef_rel']:.1f} meV, k_TF {c['kTF']:.3f} 1/A"
              + (f", dn/dmu model/gas {c['dndmu_model'] / c['dndmu_gas']:.3f}" if c['n'] > 0 else ''), flush=True)
    lev = LEVELS[a.level]
    fp = dict(model=a.model, dens=dens, temps=temps, etas=etas, level=a.level, chi=a.chi, eps_one=a.eps_one, seed=a.seed,
              adaptive=not a.no_adaptive,
              npool=a.npool, parts=a.parts)
    ck = os.path.join(HERE, 'cache', f'ckpt_{os.path.basename(a.out)}')
    done = ckpt_load(ck, fp)
    results = dict(pocket={}, sphere={}, outer={})
    timing = {}
    # 1. Pauli blocking on the pocket grids, one (n, T) at a time
    if 'pb' in a.parts:
        for li, (nt, nl) in enumerate(lev['pocket']):
            for ci, c in enumerate(combos):
                if c['n'] <= 0:
                    continue
                key = f'pocket|{nt}x{nl}|{ci}'
                if key in done:
                    results['pocket'].setdefault(f'{nt}x{nl}', {})[ci] = (unpack(done[key]['res']), done[key]['info'])
                    continue
                tc = time.time()
                tasks, info = pocket_tasks(M, c, nt, nl, a.batch, adaptive=not a.no_adaptive)
                for t in tasks:
                    t['combos'] = [ci]
                r = run_tasks(tasks, a.nproc)
                info['seconds'] = time.time() - tc
                done[key] = dict(res=pack(r), info=info)
                ckpt_save(ck, fp, done)
                results['pocket'].setdefault(f'{nt}x{nl}', {})[ci] = (r, info)
                pbc = 1e3 * (r['c+x'][ci, :, 1].sum((1, 2, 3)))
                pbv = 1e3 * (r['VBM'][ci, :, 1].sum((1, 2, 3)))
                print(f"  PB {nt}x{nl} n={c['n']:.2g} T={c['T']:g}: CBM {np.round(pbc, 3)} VBM {np.round(pbv, 4)} meV (etas); "
                      f"n_grid/n {info['n_grid'] / c['n']:.3f}, edge f {info['edge_weight']:.1e}, {info['seconds']:.0f} s", flush=True)
    # 2. sphere (screening, Fan) and 3. outer zone
    if 'scr' in a.parts:
        for (R, npan, nth, nph) in lev['sphere']:
            key = f'sphere|{R}|{npan}|{nth}|{nph}'
            if key not in done:
                tc = time.time()
                tasks, info = sphere_tasks(M, R, npan, nth, nph, a.batch)
                for t in tasks:
                    t['combos'] = list(range(len(combos)))
                r = run_tasks(tasks, a.nproc)
                info['seconds'] = time.time() - tc
                done[key] = dict(res=pack(r), info=info)
                ckpt_save(ck, fp, done)
                print(f'  sphere R={R} {npan}x8 r x {nth}x{nph} dirs: {info["npts"]} q, {info["seconds"]:.0f} s', flush=True)
            results['sphere'][key] = (unpack(done[key]['res']), done[key]['info'])
        Rmax = max(s[0] for s in lev['sphere'])
        for R in sorted({s[0] for s in lev['sphere']}):
            for m2 in lev['outer']:
                key = f'outer|{R}|{m2}'
                if key not in done:
                    tc = time.time()
                    tasks, info = outer_tasks(M, R, m2, a.batch, a.seed)
                    for t in tasks:
                        t['combos'] = list(range(len(combos)))
                    r = run_tasks(tasks, a.nproc)
                    info['seconds'] = time.time() - tc
                    done[key] = dict(res=pack(r), info=info)
                    ckpt_save(ck, fp, done)
                    print(f'  outer R={R} 2^{m2}: {info["kept"]} q, {info["seconds"]:.0f} s', flush=True)
                results['outer'][key] = (unpack(done[key]['res']), done[key]['info'])
    timing['total_s'] = time.time() - t0
    out = assemble(a, M, combos, etas, results, lev)
    out['timing'] = timing
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    json.dump(out, open(a.out, 'w'), indent=1, default=float)
    print(f'wrote {a.out} ({timing["total_s"]:.0f} s)', flush=True)
    return out


def assemble(a, M, combos, etas, results, lev):
    """Final tables: per (n, T) the CBM and VBM shifts by part, delta_eph for the gap, 300 - 20 K difference, slope, convergence."""
    cinfo = [{k: v for k, v in c.items() if k != 'chi_tab'} for c in combos]
    out = dict(doc=__doc__, args=vars(a), model=dict(tag=a.model, nbnd=M.nb, eg_dft=M.AM.eg_dft, kmin_over_X=M.kmin[0] / M.X,
                                                    masses=M.masses(), targets={n: t['J'] for n, t in M.targets.items()},
                                                    deformation_potentials=deformation_potentials(M)),
               combos=cinfo, etas_meV=[e * 1e3 for e in etas], quantities=QUANTS, qbins=QBINS)
    ie_ref = etas.index(a.eta_ref * 1e-3) if a.eta_ref * 1e-3 in etas else 0
    conv = {}
    # pocket: PB per level
    pb = {}
    for lk, d in results['pocket'].items():
        for ci, (r, info) in d.items():
            c = combos[ci]
            key = f"n={c['n']:.3g}|T={c['T']:g}"
            ent = dict(info=info)
            for tn in ('c+x', 'VBM'):
                arr = r[tn][ci] * 1e3                                           # (neta, NQ, 2, 2, NBIN)
                ent[tn] = dict(total=[float(x) for x in arr[:, 1].sum((1, 2, 3))],
                               by_valley_class=[[float(y) for y in x] for x in arr[:, 1].sum((1, 2))[:, :3]],
                               acoustic=[float(x) for x in arr[:, 1, 0].sum((1, 2))],
                               optical=[float(x) for x in arr[:, 1, 1].sum((1, 2))])
            pb.setdefault(key, {})[lk] = ent
    conv['pauli_blocking'] = pb
    # sphere + outer: screening / Fan per level
    scr = {}
    for sk, (r, info) in results['sphere'].items():
        R = float(sk.split('|')[1])
        okeys = sorted([k for k in results['outer'] if float(k.split('|')[1]) == R], key=lambda k: int(k.split('|')[2]))
        tot = {tn: r[tn] + (results['outer'][okeys[-1]][0][tn] if okeys else 0) for tn in r}
        scr[sk] = dict(info=info, outer=okeys[-1] if okeys else None, summary=summarize(tot, combos, etas),
                       sphere_only=summarize(r, combos, etas))
    for ok, (r, info) in results['outer'].items():
        scr[ok] = dict(info=info, summary=summarize(r, combos, etas))
    conv['sphere_outer'] = scr
    out['convergence'] = conv
    # final numbers: finest pocket level and finest sphere level (+ finest outer of the same R)
    final = {}
    plev = [f'{nt}x{nl}' for nt, nl in lev['pocket']]
    skeys = [f'sphere|{R}|{p}|{t}|{h}' for (R, p, t, h) in lev['sphere']]
    sfin = skeys[-1] if results['sphere'] else None
    for ci, c in enumerate(combos):
        key = f"n={c['n']:.3g}|T={c['T']:g}"
        row = dict(n=c['n'], T=c['T'], eg=c['eg'], ef_rel_meV=1e3 * c['ef_rel'] if np.isfinite(c['ef_rel']) else None)
        for ie, eta in enumerate(etas):
            ek = f'eta={eta * 1e3:g}meV'
            e = {}
            if key in pb:
                p_f = pb[key][plev[-1]]; p_c = pb[key][plev[-2]] if len(plev) > 1 else p_f
                e['PB_CBM'] = p_f['c+x']['total'][ie]; e['PB_VBM'] = p_f['VBM']['total'][ie]
                e['PB_gap'] = e['PB_CBM'] - e['PB_VBM']
                e['PB_gap_conv'] = e['PB_gap'] - (p_c['c+x']['total'][ie] - p_c['VBM']['total'][ie])
                e['PB_CBM_by_valley_class'] = p_f['c+x']['by_valley_class'][ie]
            else:
                e['PB_CBM'] = e['PB_VBM'] = e['PB_gap'] = 0.0
            if sfin:
                S = scr[sfin]['summary']
                cb, vb = S['c+x'][key][ek], S['VBM'][key][ek]
                for v in ('naive', 'hart'):
                    qn = f'scr_{v}'
                    for part in ('acoustic', 'optical', 'ac_intra', 'ac_inter', 'op_intra', 'op_inter', 'total'):
                        e[f'{qn}_{part}_CBM'] = cb[qn][part]; e[f'{qn}_{part}_VBM'] = vb[qn][part]
                        e[f'{qn}_{part}_gap'] = cb[qn][part] - vb[qn][part]
                    if len(skeys) > 1:
                        S2 = scr[skeys[-2]]['summary']
                        e[f'{qn}_total_gap_conv'] = e[f'{qn}_total_gap'] - (S2['c+x'][key][ek][qn]['total'] - S2['VBM'][key][ek][qn]['total'])
                e['fan_int_CBM'] = cb['fan_int']['total']; e['fan_int_VBM'] = vb['fan_int']['total']
                e['PB_in_sphere_and_outer_CBM'] = cb['pb']['total']   # diagnostic only: the sphere also cuts the g-type pocket
                # requested combination: PB + naive screening of all modes; consistent: PB + hartree (all modes);
                # deformation-potential form: PB + naive acoustic intraband only + hartree optical (~0)
                e['delta_naive'] = e['PB_gap'] + e['scr_naive_total_gap']
                e['delta_hartree'] = e['PB_gap'] + e['scr_hart_total_gap']
                e['delta_dp_intra'] = e['PB_gap'] + e['scr_naive_ac_intra_gap']
            row[ek] = e
        final[key] = row
    out['final'] = final
    # 300 - 20 K difference and slope over 1e19 - 1.6e20
    Ts = sorted({c['T'] for c in combos})
    diff = {}
    if len(Ts) >= 2 and sfin:
        Tlo, Thi = Ts[0], Ts[-1]
        for ie, eta in enumerate(etas):
            ek = f'eta={eta * 1e3:g}meV'
            dd = {}
            for v in ('delta_naive', 'delta_hartree', 'delta_dp_intra', 'PB_gap', 'scr_naive_total_gap', 'scr_hart_total_gap',
                      'scr_naive_acoustic_gap', 'scr_naive_optical_gap', 'scr_hart_acoustic_gap', 'scr_hart_optical_gap'):
                ns, ys, ylo, yhi = [], [], [], []
                for n in sorted({c['n'] for c in combos if c['n'] > 0}):
                    kl, kh = f'n={n:.3g}|T={Tlo:g}', f'n={n:.3g}|T={Thi:g}'
                    if kl in final and kh in final:
                        ns.append(n); ylo.append(final[kl][ek][v]); yhi.append(final[kh][ek][v])
                        ys.append(yhi[-1] - ylo[-1])
                ns, ys = np.array(ns), np.array(ys)
                sel = (ns >= 0.99e19) & (ns <= 1.61e20)
                slope = float(np.polyfit(np.log10(ns[sel]), ys[sel], 1)[0]) if sel.sum() >= 2 else None
                sl_lo = float(np.polyfit(np.log10(ns[sel]), np.array(ylo)[sel], 1)[0]) if sel.sum() >= 2 else None
                sl_hi = float(np.polyfit(np.log10(ns[sel]), np.array(yhi)[sel], 1)[0]) if sel.sum() >= 2 else None
                dd[v] = dict(n=ns.tolist(), T_lo=Tlo, T_hi=Thi, at_T_lo=ylo, at_T_hi=yhi, diff_hi_minus_lo=ys.tolist(),
                             slope_diff_meV_per_decade=slope, slope_T_lo=sl_lo, slope_T_hi=sl_hi)
            diff[ek] = dd
    out['difference'] = diff
    return out


def deformation_potentials(M, qabs=0.02):
    """Intravalley acoustic deformation potentials of the model's conduction valleys from h_v = g_m'n / S_m'n at small q:
    LA along [100]: +x valley -> Xi_d + Xi_u, +y valley -> Xi_d (Herring-Vogt). |g| = |Xi_eff| q sqrt(hbar^2 / (2 M_cell hbar w)).
    Overall sign fixed by Xi_u > 0; the relative sign comes from the ratio h_+y / h_+x (same phonon, real up to noise)."""
    hb2_2M = 7.619964 / (2 * 2 * 28.0855 * 1822.888)                               # hbar^2 / (2 M_cell), eV A^2
    q = np.array([[qabs, 0.0, 0.0]])
    wRy, u = M.phon(q)
    w = wRy[0] * RY_EV
    la = 2
    hv = {}
    for vn in ('+x', '+y'):
        tn = 'c' + vn
        ekq, Ukq = M.eig(M.targets[tn]['k'][None] + q)
        g = M.g(tn, q, Ukq, u, wRy)[0, :, 0, :]
        S = M.overlap(tn, q, Ukq)[0, :, 0]
        ms = int(np.argmax(np.abs(S)))
        hv[vn] = g[ms] / S[ms]
    scale = qabs * np.sqrt(hb2_2M / w[la])
    a = abs(hv['+x'][la]) / scale
    r = hv['+y'][la] / hv['+x'][la]
    xi_sum = a                                                                       # |Xi_d + Xi_u|
    xi_d = float(np.real(r)) * xi_sum
    xi_u = xi_sum - xi_d
    if xi_u < 0:
        xi_d, xi_u = -xi_d, -xi_u
    return dict(q=qabs, w_LA_meV=float(w[la] * 1e3), Xi_d=xi_d, Xi_u=xi_u, Xi_dil=xi_d + xi_u / 3,
                ratio_imag=float(np.imag(r)), note='eV; Xi_dil = Xi_d + Xi_u/3 is the only part the 6-valley gas screens (hartree)')


def plot(paths, png, eta_key='eta=2meV'):
    """Two panels: (a) delta_eph(n, T) best estimate (hartree) per model, 20 K dashed / 300 K solid; (b) delta(300) - delta(20)
    for the three screening treatments, with the +20 meV that the PL comparison would need."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cols = ['#257de0', '#f47230']                                                     # categorical slots 1, 2
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.0))
    for i, p in enumerate(paths):
        d = json.load(open(p))
        lab = d['model']['tag']
        D = d['difference'][eta_key]
        hv = D['delta_hartree']
        n = np.array(hv['n'])
        ax[0].plot(n, hv['at_T_hi'], '-o', color=cols[i], lw=2, ms=4, label=f'{lab}, {hv["T_hi"]:g} K')
        ax[0].plot(n, hv['at_T_lo'], '--o', color=cols[i], lw=2, ms=4, mfc='white', label=f'{lab}, {hv["T_lo"]:g} K')
        for key, ls, nm in (('delta_hartree', '-', 'Hartree (best)'), ('delta_naive', '--', r'$|g|^2/\epsilon_e^2$, all modes'),
                            ('delta_dp_intra', ':', 'DP form, acoustic intraband')):
            ax[1].plot(n, D[key]['diff_hi_minus_lo'], ls, color=cols[i], lw=2, label=f'{lab}: {nm}')
    ax[1].axhline(20, color='#999999', lw=1)
    ax[1].text(1.05e19, 18.3, 'needed to explain the 300 K PL data (+20 meV)', color='#666666', fontsize=8)
    for a in ax:
        a.set_xscale('log'); a.axhline(0, color='#cccccc', lw=0.8, zorder=0)
        a.set_xlabel('electron density n (cm$^{-3}$)')
        a.spines[['top', 'right']].set_visible(False)
    ax[0].set_ylabel(r'$\delta_{eph}(n,T)$ (meV)  [+ = gap larger]')
    ax[0].set_title('e-ph gap change with doping (PB + Hartree screening)', fontsize=10)
    ax[1].set_ylabel(r'$\delta_{eph}(n,300\,K) - \delta_{eph}(n,20\,K)$ (meV)')
    ax[1].set_title('300 K minus 20 K', fontsize=10)
    ax[0].legend(fontsize=7, frameon=False)
    ax[1].legend(fontsize=7, frameon=False, loc='upper left', bbox_to_anchor=(0.0, 0.86))
    ax[1].set_ylim(-10, 22)
    fig.tight_layout()
    fig.savefig(png, dpi=150)
    print('wrote', png)


def check_g(M, ntest=4, seed=3):
    """Batched g / phonons / bands against EPWModel.g at random k (edge targets) and q: gauge-invariant comparison."""
    rng = np.random.default_rng(seed)
    worst = dict(g=0.0, w=0.0, e=0.0)
    for tn in ('VBM', 'c+x', 'c-y'):
        t = M.targets[tn]
        q = (rng.random((ntest, 3)) - 0.5) @ M.AM.bvec * 0.8
        wRy, u = M.phon(q)
        ekq, Ukq = M.eig(t['k'][None] + q)
        g = M.g(tn, q, Ukq, u, wRy)
        for i in range(ntest):
            r = M.m.g(t['kc'], M.AM.cryst(q[i:i + 1])[0])
            gr = r['g'] * RY_EV                                                       # [m@k+q, n@k, nu]
            # |g|^2 summed over the edge manifold j and over degenerate (m) and (nu) groups is gauge invariant
            a = np.abs(gr[:, t['J'], :]) ** 2
            b = np.abs(g[i]) ** 2
            wr = np.abs(r['w']) * RY_EV
            def grp(x, e, w):
                out = []
                for gm in np.split(np.arange(len(e)), np.where(np.diff(e) > 1e-5)[0] + 1):
                    for gn in np.split(np.arange(len(w)), np.where(np.diff(w) > 1e-6)[0] + 1):
                        out.append(x[gm][:, :, gn].sum())
                return np.array(out)
            ea = r['ekq'] * RY_EV
            ga, gb_ = grp(a, ea, wr), grp(b, ea, wr)
            sc = max(ga.max(), 1e-12)
            worst['g'] = max(worst['g'], float(np.abs(ga - gb_).max() / sc))
            worst['w'] = max(worst['w'], float(np.abs(np.sort(wr) - np.sort(wRy[i] * RY_EV)).max()))
            worst['e'] = max(worst['e'], float(np.abs(r['ekq'] * RY_EV - M.AM.evbm - ekq[i]).max()))
    return worst


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--model', default='si12', help='si12 | hot18 | path to an EPW work dir')
    ap.add_argument('--dens', default='1e19,3e19,1e20,1.6e20,2e20', help='electron densities, cm^-3')
    ap.add_argument('--temps', default='20,300')
    ap.add_argument('--etas', default='1,2,5,10', help='broadening eta (meV) for the principal values')
    ap.add_argument('--eta-ref', type=float, default=2.0, help='eta (meV) quoted in the summary')
    ap.add_argument('--level', choices=list(LEVELS), default='test')
    ap.add_argument('--parts', default='pb,scr')
    ap.add_argument('--chi', choices=['gas', 'model'], default='gas',
                    help="gas: bgn_rpa 6-valley Lindhard as is; model: rescaled to the EPW model's dn/dmu")
    ap.add_argument('--no-adaptive', action='store_true',
                    help='PB pocket grid: plain eta broadening instead of cell-adaptive averaging of R and f')
    ap.add_argument('--eps-one', action='store_true', help='test: eps_e = 1 (screening parts must vanish)')
    ap.add_argument('--npool', type=int, default=400000)
    ap.add_argument('--batch', type=int, default=1000)
    ap.add_argument('--nproc', type=int, default=1)
    ap.add_argument('--seed', type=int, default=11)
    ap.add_argument('--check-g', action='store_true', help='only compare batched g with EPWModel.g and exit')
    ap.add_argument('--out', default=os.path.join(ROOT, 'results', 'eph_doping_si12.json'))
    ap.add_argument('--plot', nargs='+', help='only make the figure from these result JSONs')
    a = ap.parse_args()
    if a.plot:
        plot(a.plot, os.path.join(HERE, 'eph_doping.png'), f'eta={a.eta_ref:g}meV')
        return
    if a.check_g:
        M = Model(MODELS.get(a.model, a.model), a.model, os.path.join(HERE, 'cache'))
        print(f'[{a.model}] setup {M.setup_s:.0f} s; targets', {n: t['J'] for n, t in M.targets.items()})
        print('max rel. diff of gauge-invariant |g|^2 sums, max |dw| (eV), max |de| (eV):', check_g(M))
        return
    run(a)


if __name__ == '__main__':
    main()
