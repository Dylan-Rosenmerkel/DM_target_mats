"""Phonon-assisted (and, as a check, direct) eeh Auger coefficient of n-type Si, entirely in EPW's Wannier gauge.

Process: two conduction electrons 1, 2 collide; 1 drops into the empty valence state 3 (the hole), 2 goes up to the high
conduction state 4, and a phonon (q, nu) is absorbed (s = +1) or emitted (s = -1). With Q = momentum the electrons gain
(Q = q for absorption, -q for emission; the electron-phonon operator carrying momentum Q is the same in both cases):
    k4 = k1 + k2 - k3 + Q,        E1 + E2 + s hbar w = E3 + E4.
Second-order amplitude (Coulomb W and electron-phonon g, one virtual state m; denominators = initial - intermediate energy):
    M~_d = sum_m [ g_m1(k1,Q) <3 4|W|m 2> / (E1 + s w - E_m)          phonon on electron 1, m at k1+Q
                 + g_m2(k2,Q) <3 4|W|1 m> / (E2 + s w - E_m)          phonon on electron 2, m at k2+Q
                 + <m 4|W|1 2> g_3m(k3-Q,Q) / (E3 - s w - E_m)        phonon on the line ending in 3, m at k3-Q
                 + <3 m|W|1 2> g_4m(k4-Q,Q) / (E4 - s w - E_m) ]      phonon on the line ending in 4, m at k4-Q
    M~_x = the same with 1 <-> 2 inside every Coulomb element; every denominator gets + i eta.
Rate in the counting of direct_eeh.py (spin summed, each electron pair once; appendix "Counting" of the report):
    C_pa = (pi / 4 hbar) < (1/N_q) sum_Q sum_{nu, s} (N_nu + 1/2 + s'/2) sum_n4 (1-f4) [|M~d-M~x|^2 + |M~d|^2 + |M~x|^2]
                           delta(E1 + E2 - E3 + s w - E4) >,    s' = -s (N for absorption, N + 1 for emission)
the average running over (1, 2) from the electron distribution and 3 from the hole distribution, exactly as for the direct
term (which is the same formula with Q = 0, no phonon, no denominators). Published values (Bushick & Kioupakis, PRL 2023 and
arXiv 2207.08028) carry an extra factor 2 for both terms; ratios are convention-free.

Ingredients, all from one EPW run (auger/epw_setup.sh: PBE, 12^3 k / 6^3 q, 8 sp3 Wannier functions):
  bands and eigenvectors U(k): epw_wannier.EPWModel.bands; conduction bands scissored so that the gap equals --eg;
  g(k, Q): epw_wannier.EPWModel.g (EPW's g in Ry incl. sqrt(hbar/2 M w), here in eV), same U(k) as the wavefunctions;
  u_nk(r) = sum_j U_jn u^W_jk(r): wannier_gauge.WannierGauge on the full Born-von Karman supercell (exact at coarse k), built on
  a 16^3 grid (holds every plane wave of the 40 Ry basis) and zero-padded to 32^3 for the pair densities (no aliasing);
  W(Q) = 4 pi e^2 / (eps_v(Q) Q^2 + kappa^2), the same Cappellini model as direct_eeh.py.
Resonant virtual states (a real phonon scattering followed by a direct Auger event) make the amplitude diverge as eta -> 0;
following Bushick & Kioupakis, C is computed at several eta and fitted to a/eta + b; b is the phonon-assisted coefficient (the
a/eta part is the sequential process, already counted by the direct term with the electrons' real lifetimes).

Monte Carlo (as direct_eeh.py): electron and hole pools with occupation weights; triples (1, 2, 3) drawn in proportion to
them; one random Q (uniform in the zone) per triple; weight P = sum_{nu,s,n4} occ (1-f4) delta_sigma(...) from energies only;
a subset drawn proportional to P gets the exact amplitude; estimator mean_all(P) x mean_subset(X/P), bootstrap errors.
Electron 1 in the +x valley, electron 2 in the same / opposite / perpendicular valley (weights 1/6, 1/6, 4/6).

Run: python auger/phonon_auger.py --mode direct|pa --T 300 --n 1e18 --eg 1.1245 --k 400 --nproc 8 --out results/x.json
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from direct_eeh import (HBAR, KB, ROT, coulomb_w, fermi, electron_pool, hole_pool, solve_ef, dn_dmu, draw)  # noqa: E402
from epw_wannier import EPWModel, RY_EV  # noqa: E402
from wannier_gauge import WannierGauge  # noqa: E402

BOHR = 0.529177210903
E2 = 14.399645
NV, NC = 4, 4                      # valence / conduction bands of the 8-function model
WMIN = 1e-3                        # eV: modes softer than this are skipped (acoustic modes at Q -> 0, g -> 0 there)
# Intermediate-band convergence test (opt-in, Dec 18): AUGER_NINT="8" adds keys 'sigma|eta|n8' in which the four
# second-order sums run only over the lowest 8 bands of the model; the default keys 'sigma|eta' always use every band.
NINTS = [int(x) for x in os.environ.get('AUGER_NINT', '').split(',') if x.strip()]
# Initial-state placement test (opt-in, Dec 18): AUGER_INIT=extrema puts the two electrons exactly at their valley minima and the
# hole exactly at the valence-band maximum (Gamma, averaged over the three top bands), as in Bushick & Kioupakis, PRL 131, 076902
# (2023), instead of drawing them from the thermal distributions. Phonon occupations, Pauli blocking of the final state and the
# Fermi level are unchanged. Phonon- and impurity-assisted modes only: with Q = 0 the direct process has a single final state.
AUGER_INIT = os.environ.get('AUGER_INIT', 'thermal')
# Quasiparticle bands (opt-in, Dec 19): AUGER_QP=g0w0 remaps the kinetic energies of all states from the band edges with our
# G0W0 maps (qp_kinmap.py): conduction E = Eg + m_c(E - Eg), valence E = -m_v(-E). Matrix elements stay PBE. Default: PBE + scissor.
AUGER_QP = os.environ.get('AUGER_QP', '')


class AugerModel:
    """Bands (eV, VBM = 0, scissored), eigenvectors, wavefunctions and g at any k (cartesian 1/A), one gauge."""

    def __init__(self, wdir, eg, ngrid=16, ngrid2=32, build=True):
        self.m = EPWModel(wdir)
        self.tpa = 2 * np.pi / (self.m.alat * BOHR)                         # 2 pi / alat in 1/A
        self.bvec = self.m.bg * self.tpa                                    # rows b_i, 1/A
        nb = self.m.nbnd
        # H(k) for many k at once: H[k, a, b] = sum_R e^{2 pi i k.R} chw[a, b, R] / ndegen(R, a, b)
        nd = self.m.ndegen_k
        A = np.where(nd > 0, np.transpose(self.m.chw, (2, 0, 1)) / np.maximum(nd, 1), 0.0)
        self.Ar = A.reshape(len(A), nb * nb)
        self.evbm = self._eig_raw(np.zeros((1, 3)))[0, NV - 1]
        X = np.array([1.0, 0, 0]) * self.tpa
        x = np.linspace(0.75, 0.95, 201)[:, None] * X
        k0 = x[np.argmin(self._eig_raw(x)[:, NV])]
        for h in (2e-3, 4e-4, 8e-5):
            xs = k0 + np.linspace(-10, 10, 41)[:, None] * h * np.array([1, 0, 0])
            k0 = xs[np.argmin(self._eig_raw(xs)[:, NV])]
        self.kmin = k0
        self.eg_dft = self._eig_raw(k0[None])[0, NV] - self.evbm
        self.dsc = eg - self.eg_dft
        self.eg = eg
        self.n1, self.n2 = ngrid, ngrid2
        f = np.fft.fftfreq(ngrid2, 1.0 / ngrid2).astype(int)
        self.Gm = np.stack(np.meshgrid(f, f, f, indexing='ij'), -1) @ self.bvec          # (n2,n2,n2,3) 1/A
        self.neg = (-np.arange(ngrid2)) % ngrid2
        f1 = np.fft.fftfreq(ngrid, 1.0 / ngrid).astype(int) % ngrid2
        self.pad_ix = np.ix_(f1, f1, f1)
        if build:
            self.wg = WannierGauge(self.m, ngrid=ngrid, rbox='full')
            self.wg.build_wannier(verbose=True)
            self.W2 = np.ascontiguousarray(self.wg.W).reshape(len(self.wg.Rs), -1)     # in memory, shared by forked workers
            self._scale_g()

    def _scale_g(self):
        """epmatwp / ndegen_g once, so that g in the Wannier basis at any Q is one matrix-vector product."""
        m = self.m
        nrg = m.nrr_g
        S = np.empty((nrg, m.nmodes, m.nrr_k, m.nbnd, m.nbnd), complex)
        for ig in range(nrg):
            blk = np.array(m.epmatwp[ig])                                          # (mu, Rk, b, a)
            for mu in range(m.nmodes):
                nd = m.ndegen_g[:, ig, m.mode_atom[mu]]                            # (a,)
                S[ig, mu] = np.where(nd > 0, blk[mu] / np.maximum(nd, 1), 0.0)     # broadcast over the last axis (a)
        self.gS = S.reshape(nrg, -1)

    def gq(self, Q):
        """Same as EPWModel.gq_wannier(cryst(Q)): eptmp[a, b, Rk, mu]."""
        ph = np.exp(2j * np.pi * self.m.irvec_g @ self.cryst(Q)[0])
        out = (ph @ self.gS).reshape(self.m.nmodes, self.m.nrr_k, self.m.nbnd, self.m.nbnd)
        return np.transpose(out, (3, 2, 1, 0))

    def uw(self, kc):
        ph = np.exp(2j * np.pi * self.wg.Rs @ kc)
        s = (ph @ self.W2).reshape(self.m.nbnd, -1)
        return s * np.exp(-2j * np.pi * self.wg.fr @ kc)[None, :]

    # ---- energies
    def cryst(self, k):
        return np.linalg.solve(self.m.bg.T, np.atleast_2d(k).T / self.tpa).T

    def _eig_raw(self, k, chunk=20000):
        kc = self.cryst(k)
        out = np.empty((len(kc), self.m.nbnd))
        for i in range(0, len(kc), chunk):
            ph = np.exp(2j * np.pi * kc[i:i + chunk] @ self.m.irvec_k.T)
            H = (ph @ self.Ar).reshape(-1, self.m.nbnd, self.m.nbnd)
            out[i:i + chunk] = np.linalg.eigvalsh(0.5 * (H + np.conj(np.transpose(H, (0, 2, 1))))) * RY_EV
        return out

    def _qp(self, e):
        if not AUGER_QP:
            return e
        if not hasattr(self, '_qpm'):
            from qp_kinmap import qp_maps
            self._qpm = qp_maps()
        e = np.array(e, float)
        mc, mv = self._qpm['c'][0], self._qpm['v'][0]
        e[..., NV:] = self.eg + mc(np.maximum(e[..., NV:] - self.eg, 0.0))
        e[..., :NV] = -mv(np.maximum(-e[..., :NV], 0.0))
        return e

    def E(self, k):
        e = self._eig_raw(k) - self.evbm
        e[:, NV:] += self.dsc
        return self._qp(e)

    def phonon_w(self, Q):
        """Phonon energies (eV, |.|) at each Q (cartesian 1/A), (N, 6)."""
        return np.array([np.abs(self.m.phonons(q)[0]) * RY_EV for q in self.cryst(Q)])

    # ---- one state: energies, eigenvectors and wavefunctions (band basis) on the padded grid
    def state(self, k):
        kc = self.cryst(k)[0]
        e, U = self.m.bands(kc)
        eV = e * RY_EV - self.evbm
        eV[NV:] += self.dsc
        eV = self._qp(eV)
        u = U.T @ self.uw(kc)                                            # (nb, n1^3)
        n1, n2 = self.n1, self.n2
        c = np.fft.fftn(u.reshape(-1, n1, n1, n1), axes=(1, 2, 3)) / n1 ** 3
        C = np.zeros((len(u), n2, n2, n2), complex)
        C[(slice(None),) + self.pad_ix] = c
        u2 = np.fft.ifftn(C, axes=(1, 2, 3)) * n2 ** 3
        return dict(k=np.asarray(k, float), kc=kc, e=eV, eRy=e, U=U, u=u2)

    def rho(self, ua, ub):
        """rho_ab(G) = (1/Omega) int u_a^* u_b e^{-iGr}; ua, ub broadcastable (..., n2, n2, n2)."""
        return np.fft.fftn(np.conj(ua) * ub, axes=(-3, -2, -1)) / self.n2 ** 3

    def flip(self, r):
        return r[..., self.neg[:, None, None], self.neg[None, :, None], self.neg[None, None, :]]

    def W(self, q0, kappa2, eps0):
        return coulomb_w(np.linalg.norm(q0 + self.Gm, axis=-1), kappa2, eps0)


# ------------------------------------------------------------------------------------------------ the amplitude
def coul(W, rA, rBf):
    """sum_G W(G) rA(G) rB(-G); rA, rBf broadcastable with a leading band axis."""
    return np.sum(W * rA * rBf, axis=(-3, -2, -1))


def sample_x(AM, smp, opt):
    """Exact X for one sample (dict with k1..k3, Q, bands b1..b3, E1..E3, E4 (nc,), w (6,), occ, mode) for every sigma, eta."""
    kap2, eps0 = opt['kappa2'], opt['eps0']
    k1, k2, k3, Q = smp['k1'], smp['k2'], smp['k3'], smp['Q']
    n1, n2, n3 = NV + smp['b1'], NV + smp['b2'], smp['b3']
    k4 = k1 + k2 - k3 + Q
    S1, S2, S3, S4 = AM.state(k1), AM.state(k2), AM.state(k3), AM.state(k4)
    u1, u2, u3 = S1['u'][n1], S2['u'][n2], S3['u'][n3]
    E1, E2_, E3 = S1['e'][n1], S2['e'][n2], S3['e'][n3]
    E4 = S4['e'][NV:]
    sig, etas = opt['sigmas'], opt['etas']
    ef, kT = opt['ef'], opt['kT']
    pauli4 = 1 - fermi((E4 - ef) / kT)
    r31, r32 = AM.rho(u3, u1), AM.rho(u3, u2)
    Wd, Wx = AM.W(k1 - k3, kap2, eps0), AM.W(k2 - k3, kap2, eps0)
    if opt['mode'] == 'direct':
        out = {s: 0.0 for s in sig}
        for j in range(NC):
            u4 = S4['u'][NV + j]
            md = coul(Wd, r31, AM.flip(AM.rho(u4, u2)))
            mx = coul(Wx, r32, AM.flip(AM.rho(u4, u1)))
            br = abs(md - mx) ** 2 + abs(md) ** 2 + abs(mx) ** 2
            dE = E1 + E2_ - E3 - E4[j]
            for s in sig:
                out[s] += pauli4[j] * br * np.exp(-0.5 * (dE / s) ** 2) / (s * np.sqrt(2 * np.pi))
        return {s: float(v) for s, v in out.items()}
    if opt['mode'] == 'imp':
        return _sample_imp(AM, smp, opt, S1, S2, S3, S4, u1, u2, u3, E1, E2_, E3, E4, pauli4, r31, r32, Wd, Wx)
    # ---- phonon-assisted
    SA, SB, SC, SD = AM.state(k1 + Q), AM.state(k2 + Q), AM.state(k3 - Q), AM.state(k4 - Q)
    ept = AM.gq(Q)
    def gmat(sk, skq):
        r = AM.m.g(sk['kc'], AM.cryst(Q)[0], eptmp=ept, e_k=(sk['eRy'], sk['U']), e_kq=(skq['eRy'], skq['U']))
        return r['g'] * RY_EV, np.abs(r['w']) * RY_EV
    gA, w = gmat(S1, SA)                       # [m@k1+Q, n@k1, nu]
    gB, _ = gmat(S2, SB)                       # [m@k2+Q, n@k2, nu]
    gC, _ = gmat(SC, S3)                       # [3@k3, m@k3-Q, nu]
    gD, _ = gmat(SD, S4)                       # [4@k4, m@k4-Q, nu]
    uA, uB, uC, uD = SA['u'], SB['u'], SC['u'], SD['u']
    WA = AM.W(SA['k'] - k3, kap2, eps0)        # <3 4|W|m 2>: q0 = kA - k3
    WB = AM.W(SB['k'] - k3, kap2, eps0)        # <3 4|W|m 1> (exchange of leg 2): q0 = kB - k3
    WC1 = AM.W(k1 - SC['k'], kap2, eps0)       # <m 4|W|1 2>
    WC2 = AM.W(k2 - SC['k'], kap2, eps0)       # <m 4|W|2 1>
    r3A, r3B = AM.rho(u3[None], uA), AM.rho(u3[None], uB)                  # (8, grid)
    rC1, rC2 = AM.rho(uC, u1[None]), AM.rho(uC, u2[None])
    rD2f, rD1f = AM.flip(AM.rho(uD, u2[None])), AM.flip(AM.rho(uD, u1[None]))
    L4d = coul(Wd, r31[None], rD2f)            # <3 m|W|1 2>, m at kD
    L4x = coul(Wx, r32[None], rD1f)            # <3 m|W|2 1>
    occN = 1.0 / np.expm1(np.maximum(w, 1e-12) / kT)
    out = {(s, e): 0.0 for s in sig for e in etas}
    outr = {(s, e, ni): 0.0 for s in sig for e in etas for ni in NINTS}
    mk = {ni: np.arange(len(SA['e'])) < ni for ni in NINTS}
    for j in range(NC):
        n4 = NV + j
        u4 = S4['u'][n4]
        r42f, r41f = AM.flip(AM.rho(u4, u2)), AM.flip(AM.rho(u4, u1))
        r4Af, r4Bf = AM.flip(AM.rho(u4[None], uA)), AM.flip(AM.rho(u4[None], uB))
        L1d = coul(WA, r3A, r42f[None])        # <3 4|W|m 2>
        L1x = coul(Wx, r32[None], r4Af)        # <3 4|W|2 m>
        L2d = coul(Wd, r31[None], r4Bf)        # <3 4|W|1 m>
        L2x = coul(WB, r3B, r41f[None])        # <3 4|W|m 1>
        L3d = coul(WC1, rC1, r42f[None])       # <m 4|W|1 2>
        L3x = coul(WC2, rC2, r41f[None])       # <m 4|W|2 1>
        for nu in range(len(w)):
            if w[nu] < WMIN:
                continue
            for sgn in (+1, -1):
                dE = E1 + E2_ - E3 + sgn * w[nu] - E4[j]
                wts = {s: np.exp(-0.5 * (dE / s) ** 2) / (s * np.sqrt(2 * np.pi)) for s in sig}
                if max(wts.values()) < 1e-12:
                    continue
                occ = occN[nu] if sgn > 0 else occN[nu] + 1.0
                a1 = gA[:, n1, nu]; a2 = gB[:, n2, nu]; a3 = gC[n3, :, nu]; a4 = gD[n4, :, nu]
                for e in etas:
                    d1 = 1.0 / (E1 + sgn * w[nu] - SA['e'] + 1j * e)
                    d2 = 1.0 / (E2_ + sgn * w[nu] - SB['e'] + 1j * e)
                    d3 = 1.0 / (E3 - sgn * w[nu] - SC['e'] + 1j * e)
                    d4 = 1.0 / (E4[j] - sgn * w[nu] - SD['e'] + 1j * e)
                    td = a1 * L1d * d1 + a2 * L2d * d2 + L3d * a3 * d3 + L4d * a4 * d4      # per intermediate band m
                    tx = a1 * L1x * d1 + a2 * L2x * d2 + L3x * a3 * d3 + L4x * a4 * d4
                    Md, Mx = np.sum(td), np.sum(tx)
                    br = abs(Md - Mx) ** 2 + abs(Md) ** 2 + abs(Mx) ** 2
                    for s in sig:
                        out[(s, e)] += occ * pauli4[j] * wts[s] * br
                    for ni in NINTS:
                        mdr, mxr = np.sum(td[mk[ni]]), np.sum(tx[mk[ni]])
                        brr = abs(mdr - mxr) ** 2 + abs(mdr) ** 2 + abs(mxr) ** 2
                        for s in sig:
                            outr[(s, e, ni)] += occ * pauli4[j] * wts[s] * brr
    res = {f'{s}|{e}': float(v) for (s, e), v in out.items()}
    res.update({f'{s}|{e}|n{ni}': float(v) for (s, e, ni), v in outr.items()})
    return res


def sample_q_imp(AM, m, b, rng, rmax=0.80):
    """Q for impurity-assisted Auger: half uniform in the reciprocal cell, half from p(Q) ~ 1/(Q^2+b^2)^2 inside |Q| < rmax
    (the sphere fits inside the cell (-1/2..1/2) @ bvec, whose faces are 0.82 1/A away). Returns Q and the weight
    w_Q = (1/V_cell) / p_mix(Q), so that mean(w_Q f(Q)) = cell average of f."""
    vz = abs(np.linalg.det(AM.bvec))
    r = np.linspace(0, rmax, 4001)
    pr = r ** 2 / (r ** 2 + b ** 2) ** 2
    cdf = np.concatenate([[0], np.cumsum(0.5 * (pr[1:] + pr[:-1]) * np.diff(r))])
    Z = 4 * np.pi * cdf[-1]                                             # int_{|Q|<rmax} d^3Q / (Q^2+b^2)^2
    half = rng.random(m) < 0.5
    Q = (rng.random((m, 3)) - 0.5) @ AM.bvec
    nr = int((~half).sum())
    rr = np.interp(rng.random(nr) * cdf[-1], cdf, r)
    v = rng.normal(size=(nr, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
    Q[~half] = rr[:, None] * v
    q = np.linalg.norm(Q, axis=1)
    p = 0.5 / vz + np.where(q < rmax, 0.5 / (q ** 2 + b ** 2) ** 2 / Z, 0.0)
    return Q, (1.0 / vz) / p


def _sample_imp(AM, smp, opt, S1, S2, S3, S4, u1, u2, u3, E1, E2_, E3, E4, pauli4, r31, r32, Wd, Wx):
    """Impurity-assisted: the electron-phonon g of each leg replaced by the screened Coulomb potential of one ionized donor,
    V_mn(k, Q) = sum_G v(Q+G) rho_mn(-G), v(q) = 4 pi e^2 / (eps_v(q) q^2 + kappa_s^2) (static: elastic, free carriers screen),
    summed incoherently over randomly placed donors: |g_eff|^2 = (N_I / Omega_cell) |V_mn|^2, elastic (omega = 0), occupation 1.
    Same four legs, direct and exchange, as the phonon-assisted amplitude; the donor phase e^{-iQ.R} is common to all legs."""
    kap2, eps0 = opt['kappa2'], opt['eps0']
    k1, k2, k3, Q = smp['k1'], smp['k2'], smp['k3'], smp['Q']
    n1, n2, n3 = NV + smp['b1'], NV + smp['b2'], smp['b3']
    k4 = k1 + k2 - k3 + Q
    sig, etas = opt['sigmas'], opt['etas']
    SA, SB, SC, SD = AM.state(k1 + Q), AM.state(k2 + Q), AM.state(k3 - Q), AM.state(k4 - Q)
    Vi = AM.W(Q, opt['kappa2_imp'], eps0) * np.sqrt(opt['nimp_A3'] / opt['omega'])   # (grid,), eV
    def vme(ua, ub):                                   # sqrt(N_I/Omega) <a| V |b>, ua/ub broadcast (bands, grid)
        return coul(Vi, 1.0, AM.flip(AM.rho(ua, ub)))
    uA, uB, uC, uD = SA['u'], SB['u'], SC['u'], SD['u']
    a1 = vme(uA, u1[None])                             # [m@k1+Q] <- 1
    a2 = vme(uB, u2[None])                             # [m@k2+Q] <- 2
    a3 = vme(u3[None], uC)                             # 3 <- [m@k3-Q]
    WA = AM.W(SA['k'] - k3, kap2, eps0)
    WB = AM.W(SB['k'] - k3, kap2, eps0)
    WC1 = AM.W(k1 - SC['k'], kap2, eps0)
    WC2 = AM.W(k2 - SC['k'], kap2, eps0)
    r3A, r3B = AM.rho(u3[None], uA), AM.rho(u3[None], uB)
    rC1, rC2 = AM.rho(uC, u1[None]), AM.rho(uC, u2[None])
    rD2f, rD1f = AM.flip(AM.rho(uD, u2[None])), AM.flip(AM.rho(uD, u1[None]))
    L4d = coul(Wd, r31[None], rD2f)
    L4x = coul(Wx, r32[None], rD1f)
    out = {(s, e): 0.0 for s in sig for e in etas}
    for j in range(NC):
        n4 = NV + j
        dE = E1 + E2_ - E3 - E4[j]
        wts = {s: np.exp(-0.5 * (dE / s) ** 2) / (s * np.sqrt(2 * np.pi)) for s in sig}
        if max(wts.values()) < 1e-12:
            continue
        u4 = S4['u'][n4]
        a4 = vme(u4[None], uD)                         # 4 <- [m@k4-Q]
        r42f, r41f = AM.flip(AM.rho(u4, u2)), AM.flip(AM.rho(u4, u1))
        r4Af, r4Bf = AM.flip(AM.rho(u4[None], uA)), AM.flip(AM.rho(u4[None], uB))
        L1d = coul(WA, r3A, r42f[None]); L1x = coul(Wx, r32[None], r4Af)
        L2d = coul(Wd, r31[None], r4Bf); L2x = coul(WB, r3B, r41f[None])
        L3d = coul(WC1, rC1, r42f[None]); L3x = coul(WC2, rC2, r41f[None])
        for e in etas:
            d1 = 1.0 / (E1 - SA['e'] + 1j * e)
            d2 = 1.0 / (E2_ - SB['e'] + 1j * e)
            d3 = 1.0 / (E3 - SC['e'] + 1j * e)
            d4 = 1.0 / (E4[j] - SD['e'] + 1j * e)
            Md = np.sum(a1 * L1d * d1) + np.sum(a2 * L2d * d2) + np.sum(L3d * a3 * d3) + np.sum(L4d * a4 * d4)
            Mx = np.sum(a1 * L1x * d1) + np.sum(a2 * L2x * d2) + np.sum(L3x * a3 * d3) + np.sum(L4x * a4 * d4)
            br = abs(Md - Mx) ** 2 + abs(Md) ** 2 + abs(Mx) ** 2
            for s in sig:
                out[(s, e)] += smp['wq'] * pauli4[j] * wts[s] * br
    return {f'{s}|{e}': float(v) for (s, e), v in out.items()}


_AM = None
_OPT = None


def _work(smp):
    return sample_x(_AM, smp, _OPT)


# ------------------------------------------------------------------------------------------------ driver
def run(a):
    global _AM, _OPT
    t0 = time.time()
    rng = np.random.default_rng(a.seed)
    AM = AugerModel(os.path.expanduser(a.wdir), a.eg, ngrid=a.ngrid)
    print(f'model ready ({time.time() - t0:.0f} s): Eg(DFT) {AM.eg_dft:.4f} eV, scissor {AM.dsc:+.4f}, kmin {AM.kmin[0] / AM.tpa:.4f} X',
          flush=True)
    kT = KB * a.T
    ke, Ee, vole = electron_pool(AM, a.npool, a.bl, a.bt, rng)
    kh, Eh, volh = hole_pool(AM, a.npool, a.bh, rng)
    ef, nchk = solve_ef(Ee, vole, a.n, a.T)
    fe = fermi((Ee - ef) / kT)
    fh = np.exp(np.minimum(Eh, 0.0) / kT)
    kappa2 = 4 * np.pi * E2 * dn_dmu(Ee, vole, ef, a.T) if a.screen == 'static' else 0.0
    sigmas = [float(s) for s in a.sigmas.split(',')]
    etas = [float(s) for s in a.etas.split(',')] if a.mode in ('pa', 'imp') else [0.0]
    kappa2_imp = 4 * np.pi * E2 * dn_dmu(Ee, vole, ef, a.T)          # static free-carrier screening of the donor potential
    nimp = a.nimp if a.nimp > 0 else a.n
    s_sel = sigmas[len(sigmas) // 2]
    _AM = AM
    _OPT = dict(mode=a.mode, kappa2=kappa2, eps0=a.eps0, sigmas=sigmas, etas=etas, ef=ef, kT=kT, kappa2_imp=kappa2_imp,
                nimp_A3=nimp * 1e-24, omega=(2 * np.pi) ** 3 / abs(np.linalg.det(AM.bvec)))
    res = dict(args=vars(a), init=AUGER_INIT, qp=AUGER_QP or 'pbe', eg_dft=AM.eg_dft, kmin_over_X=AM.kmin[0] / AM.tpa, E_F_above_CBM=ef - a.eg, n_check=nchk,
               kappa=float(np.sqrt(kappa2)))
    print(json.dumps({k: res[k] for k in ('E_F_above_CBM', 'n_check', 'kappa')}, default=float), flush=True)
    classes = {}
    pool = Pool(a.nproc) if a.nproc > 1 else None
    for cls in ('xx', 'x-x', 'xy'):
        i1, b1 = draw(fe, a.m, rng)
        i2, b2 = draw(fe, a.m, rng)
        i3, b3 = draw(fh, a.m, rng)
        k1, k2, k3 = ke[i1], ke[i2] @ ROT[cls].T, kh[i3]
        E1, E2_, E3 = Ee[i1, b1], Ee[i2, b2], Eh[i3, b3]
        if AUGER_INIT == 'extrema':
            assert a.mode in ('pa', 'imp'), 'AUGER_INIT=extrema needs --mode pa or imp'
            kv = np.asarray(AM.kmin, float).reshape(1, 3)
            k1 = np.repeat(kv, a.m, 0); k2 = np.repeat(kv @ ROT[cls].T, a.m, 0); k3 = np.zeros((a.m, 3))
            b1 = np.zeros(a.m, int); b2 = np.zeros(a.m, int); b3 = rng.integers(0, 3, a.m)
            Ec = AM.E(np.vstack([kv, kv @ ROT[cls].T]))[:, NV]; Ev = AM.E(np.zeros((1, 3)))[0]
            E1 = np.full(a.m, Ec[0]); E2_ = np.full(a.m, Ec[1]); E3 = Ev[1 + b3]
        if a.mode == 'pa':
            Q = (rng.random((a.m, 3)) - 0.5) @ AM.bvec                       # uniform in one reciprocal cell = one zone
            w = AM.phonon_w(Q)                                                  # (m, 6)
            occ = np.stack([1 / np.expm1(np.maximum(w, 1e-12) / kT), 1 / np.expm1(np.maximum(w, 1e-12) / kT) + 1], -1)
            occ[w < WMIN] = 0.0
            sgn = np.array([1.0, -1.0])
            wq = np.ones(a.m)
        elif a.mode == 'imp':
            kap = np.sqrt(kappa2_imp / a.eps0)
            Q, wq = sample_q_imp(AM, a.m, max(kap, 0.05), rng)
            w = np.zeros((a.m, 1)); occ = (wq / (np.sum(Q ** 2, 1) + kap ** 2 + 0.01) ** 2)[:, None, None]; sgn = np.array([0.0])
        else:
            wq = np.ones(a.m)
            Q = np.zeros((a.m, 3)); w = np.zeros((a.m, 1)); occ = np.ones((a.m, 1, 1)); sgn = np.array([0.0])
        E4 = AM.E(k1 + k2 - k3 + Q)[:, NV:]                                     # (m, nc)
        pauli4 = 1 - fermi((E4 - ef) / kT)
        dE = (E1 + E2_ - E3)[:, None, None, None] + sgn[None, None, :, None] * w[:, :, None, None] - E4[:, None, None, :]
        def gauss(s):
            g = np.exp(-0.5 * (dE / s) ** 2) / (s * np.sqrt(2 * np.pi))
            return (g * occ[:, :, :, None] * pauli4[:, None, None, :]).sum((1, 2, 3))
        P = gauss(s_sel)
        meanP = {s: float(gauss(s).mean()) for s in sigmas}
        sel = rng.choice(a.m, size=a.k, p=P / P.sum())
        smps = [dict(k1=k1[t], k2=k2[t], k3=k3[t], Q=Q[t], b1=int(b1[t]), b2=int(b2[t]), b3=int(1 + b3[t]), wq=float(wq[t]))
                for t in sel]
        tc = time.time()
        X = pool.map(_work, smps, chunksize=1) if pool else [_work(s) for s in smps]
        keys = list(X[0].keys())
        est = {}
        for kk in keys:
            x = np.array([d[kk] for d in X]) / P[sel]
            boots = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(400)]
            est[kk] = dict(value=meanP[s_sel] * x.mean(), err=meanP[s_sel] * np.std(boots))
        classes[cls] = dict(meanP=meanP, est=est, seconds=time.time() - tc,
                            x={kk: (np.array([d[kk] for d in X]) / P[sel]).tolist() for kk in keys})
        print(f'{cls}: {a.k} samples in {time.time() - tc:.0f} s; ' +
              ', '.join(f"{kk}: {est[kk]['value']:.3g}+-{est[kk]['err']:.1g}" for kk in keys), flush=True)
    if pool:
        pool.close()
    pref = np.pi / (4 * HBAR) * 1e-48
    C = {}
    for kk in classes['xx']['est']:
        v = (classes['xx']['est'][kk]['value'] + classes['x-x']['est'][kk]['value'] + 4 * classes['xy']['est'][kk]['value']) / 6
        e = np.sqrt(classes['xx']['est'][kk]['err'] ** 2 + classes['x-x']['est'][kk]['err'] ** 2
                    + 16 * classes['xy']['est'][kk]['err'] ** 2) / 6
        C[kk] = dict(C_cm6_s=pref * v, err=pref * e)
    res.update(classes=classes, C=C, seconds=time.time() - t0)
    print(f'C_{a.mode}: ' + ', '.join(f"{kk}: {C[kk]['C_cm6_s']:.3e} +- {C[kk]['err']:.1e}" for kk in C), flush=True)
    if a.mode in ('pa', 'imp') and len(etas) >= 2:              # C(eta) = a/eta + b at the middle sigma
        e_arr = np.array(etas)
        c_arr = np.array([C[f'{s_sel}|{e}']['C_cm6_s'] for e in etas])
        err = np.array([C[f'{s_sel}|{e}']['err'] for e in etas])
        Afit = np.vstack([1 / e_arr, np.ones_like(e_arr)]).T
        wls = 1 / np.maximum(err, 1e-40)
        coef, *_ = np.linalg.lstsq(Afit * wls[:, None], c_arr * wls, rcond=None)
        # correlated bootstrap: the same resampled samples are used for every eta, so the fit error is honest
        xs = {c: np.array([classes[c]['x'][f'{s_sel}|{e}'] for e in etas]) for c in classes}   # (neta, k)
        wcls = {'xx': 1 / 6, 'x-x': 1 / 6, 'xy': 4 / 6}
        A2 = np.vstack([1 / e_arr, np.ones_like(e_arr)]).T
        A3 = np.vstack([1 / e_arr, np.ones_like(e_arr), e_arr]).T
        bb2, bb3 = [], []
        for _ in range(1000):
            cb = sum(wcls[c] * classes[c]['meanP'][s_sel] * xs[c][:, rng.integers(0, xs[c].shape[1], xs[c].shape[1])].mean(1)
                     for c in classes) * pref
            bb2.append(np.linalg.lstsq(A2 * wls[:, None], cb * wls, rcond=None)[0][1])
            bb3.append(np.linalg.lstsq(A3 * wls[:, None], cb * wls, rcond=None)[0][1])
        coef3, *_ = np.linalg.lstsq(A3 * wls[:, None], c_arr * wls, rcond=None)
        res['eta_fit'] = dict(a=float(coef[0]), b=float(coef[1]), b_err=float(np.std(bb2)), sigma=s_sel,
                              b3=float(coef3[1]), b3_err=float(np.std(bb3)), c3=float(coef3[2]))
        print(f'eta fit at sigma {s_sel}: C_pa = b = {coef[1]:.3e} +- {np.std(bb2):.1e} cm^6/s (a/eta term {coef[0]:.3e}); '
              f'with c*eta: {coef3[1]:.3e} +- {np.std(bb3):.1e}', flush=True)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    json.dump(res, open(a.out, 'w'), indent=1, default=float)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', choices=['direct', 'pa', 'imp'], default='pa')
    ap.add_argument('--wdir', default=os.path.expandvars('$DMT_WORK/pcc_fp/epw_si12'))
    ap.add_argument('--T', type=float, default=300.0)
    ap.add_argument('--n', type=float, default=1e18)
    ap.add_argument('--eg', type=float, default=1.1245)
    ap.add_argument('--eps0', type=float, default=11.7)
    ap.add_argument('--nimp', type=float, default=0.0, help='ionized donors per cm^3 for --mode imp (default: = --n)')
    ap.add_argument('--screen', choices=['none', 'static'], default='none')
    ap.add_argument('--npool', type=int, default=200000)
    ap.add_argument('--m', type=int, default=200000)
    ap.add_argument('--k', type=int, default=400)
    ap.add_argument('--bl', type=float, default=0.30)
    ap.add_argument('--bt', type=float, default=0.16)
    ap.add_argument('--bh', type=float, default=0.30)
    ap.add_argument('--sigmas', default='0.006,0.012,0.024')
    ap.add_argument('--etas', default='0.01,0.02,0.04')
    ap.add_argument('--ngrid', type=int, default=16)
    ap.add_argument('--nproc', type=int, default=1)
    ap.add_argument('--seed', type=int, default=11)
    ap.add_argument('--out', default='phonon_auger.json')
    run(ap.parse_args())


if __name__ == '__main__':
    main()
