"""Band-resolved impact ionization of Si for the cascade (docs/theory/ii_band_rate_derivation.md; plan doc section 10).

Rate of a carrier in Bloch state (n, k) (derivation and free-band proof in the doc):
    Gamma_nk = 2 sum_{n'} int d^3q/(2pi)^3 4pi/|q|^2 |rho_{n'n}(k, q)|^2 W_eff(q, eps_nk - eps_{n',k-q})
on the EPW Wannier bands (TB-gauge overlaps, Verdi & Giustino 2015), q minimal image, W the RPA+LFE loss function.
Physics options (each switchable, so its effect can be isolated):
  dir   direction-resolved loss function: W_eff(q, w) = W(|q|, w) * A(q, w), A = S(q, w) / <S>_{|q|}(w), with
        S(q, w) = sum_{k,v,c} |<c,k+q|e^{iqr}|v,k>|^2 delta(w - e_c(k+q) + e_v(k)) the band pair spectrum (Im eps ~ v(q) S / Omega). The
        shell-averaged W of the response package smears the near-gap indirect pair excitations (gap along Delta, q ~ 0.85 X) over all
        directions; A restores them. Applied for w <= W_DIR_MAX (near-gap; above it Re eps / LFE dominate and A -> 1).
  gamma collision (lifetime) broadening of the energy conservation: the on-shell delta is replaced by a Lorentzian of HWHM
        gamma = hbar (Gamma_i + Gamma_f) / 2 ~ hbar Gamma_ph (EPW phonon rates at T), truncated at 5 gamma (spectral-function picture
        of a hot quasiparticle; relaxes energy/momentum conservation near threshold, = the resonant part of phonon-assisted
        impact ionization; temperature dependent through the phonon occupation).
Secondary birth: per initial-energy shell, the joint distribution of energy loss w and |q| of the ionizing collisions (from the same
integrand), and per (w, |q|) the electron/hole split of the created pair from S(q, w) resolved in the electron energy (momentum and
energy conserving on the bands, with overlaps), replacing the joint-DOS split.
First-collision memory: ratio R(E) of the rate at optically excited states (vertical transitions weighted by |<c|v|v>|^2 from the TB
velocity dH/dk) to the shell mean, for the first event of a photo-excited carrier.
Build with src/analysis/ii_band_build.py -> $DMT_WORK/ii_band/Si_band_tables.npz; use via BandTables.
"""
from __future__ import annotations

import os
import re

import numpy as np

HA = 27.211386245988; BOHR = 0.529177210903; AU_T = 2.4188843265857e-17; HBAR_EVS = 6.582119569e-16
W_DIR_MAX = 6.0


# ----------------------------------------------------------------------------------------------------------------- band model
def wannier_model(wdir, prefix='si'):
    """Read Wannier90 / EPW tight-binding model: returns dict(A (lattice rows, bohr), recip, tau (WF centres, bohr), R (int), H (R,m,n),
    deg) (H already divided by the WS degeneracies)."""
    wout = open(os.path.join(wdir, f'{prefix}.wout')).read()
    A = np.array([[float(x) for x in re.search(rf'a_{i}\s+([-0-9.]+)\s+([-0-9.]+)\s+([-0-9.]+)', wout).groups()] for i in (1, 2, 3)]) / BOHR
    fin = wout[wout.rfind('Final State'):]
    tau = np.array([[float(x) for x in m] for m in re.findall(r'WF centre and spread\s+\d+\s+\(\s*([-0-9.]+),\s*([-0-9.]+),\s*([-0-9.]+)\s*\)', fin)]) / BOHR
    L = open(os.path.join(wdir, f'{prefix}_hr.dat')).read().split('\n')
    nw = int(L[1]); nr = int(L[2]); nl = (nr + 14) // 15
    deg = np.array(' '.join(L[3:3 + nl]).split(), int)
    dat = np.array(' '.join(L[3 + nl:]).split(), float).reshape(-1, 7)
    R = dat[::nw * nw, :3].astype(int)
    H = (dat[:, 5] + 1j * dat[:, 6]).reshape(nr, nw, nw).transpose(0, 2, 1) / deg[:, None, None]
    return dict(A=A, recip=2 * np.pi * np.linalg.inv(A).T, tau=tau[:nw], R=R, H=H, nw=nw)


def tb_bands(model, kf, velocity=False):
    """Eigenvalues (eV), TB-gauge eigenvectors and optionally the velocity matrices <m|dH/dk|n> (eV bohr, Cartesian) at fractional kf."""
    R, H, tau, recip, A = model['R'], model['H'], model['tau'], model['recip'], model['A']
    ph = np.exp(2j * np.pi * kf @ R.T)
    Hk = np.einsum('kr,rmn->kmn', ph, H)
    kc = kf @ recip
    pt = np.exp(1j * kc @ tau.T)
    Hk = np.conj(pt)[:, :, None] * Hk * pt[:, None, :]
    Hk = 0.5 * (Hk + np.conj(Hk.transpose(0, 2, 1)))
    E, V = np.linalg.eigh(Hk)
    if not velocity:
        return E, V
    Rc = R @ A                                                                  # Cartesian lattice vectors (bohr)
    dtau = tau[None, :, :] - tau[:, None, :]                                    # tau_n - tau_m  (m, n, 3)
    vel = []
    for a in range(3):                                                          # dH_tb/dk_a = sum_R i (R + tau_n - tau_m)_a e^{...} H
        dH = np.einsum('kr,rmn->kmn', ph * 1j * Rc[None, :, a], H)
        dH = np.conj(pt)[:, :, None] * dH * pt[:, None, :] + 1j * dtau[None, :, :, a] * (np.conj(pt)[:, :, None] * np.einsum('kr,rmn->kmn', ph, H) * pt[:, None, :])
        vel.append(np.einsum('kmi,kmn,knj->kij', np.conj(V), dH, V))
    return E, V, np.stack(vel, -1)                                              # (k, i, j, 3)


def grid_frac(N):
    i = np.arange(N) / N
    return np.array(np.meshgrid(i, i, i, indexing='ij')).reshape(3, -1).T


def min_image(N, recip):
    """Minimal-image Cartesian q (1/bohr) of each grid displacement (N,N,N,3) and its norm."""
    i = np.arange(N); i = np.where(i > N // 2, i - N, i)
    f = np.array(np.meshgrid(i, i, i, indexing='ij')).reshape(3, -1).T / N
    best = None; qb = None
    for g in np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1], indexing='ij')).reshape(3, -1).T:
        q = (f + g) @ recip; n = np.linalg.norm(q, axis=1)
        if best is None:
            best, qb = n, q
        else:
            s = n < best; best = np.where(s, n, best); qb[s] = q[s]
    return qb.reshape(N, N, N, 3), best.reshape(N, N, N)


class Loss:
    """Bilinear W(|q|, w) on a (refined) uniform w grid; q in 1/bohr, w in eV; zero below E_g. gamma > 0: convolved with a Lorentzian of
    HWHM gamma truncated at 5 gamma (normalised), evaluated on the refined grid."""
    def __init__(self, q_invA, w_eV, elf, Eg, gamma=0.0, dw=0.01, wmax=40.0):
        q = np.asarray(q_invA, float) * BOHR; w0 = np.asarray(w_eV, float); W0 = np.clip(np.nan_to_num(np.asarray(elf, float)), 0, None)
        keep = q > 0; q, W0 = q[keep], W0[keep]
        W0[:, w0 < Eg] = 0.0
        w = np.arange(0.0, wmax + dw / 2, dw)
        W = np.array([np.interp(w, w0, row) for row in W0])
        W[:, w < Eg] = 0.0                                                     # the edge is sharp on the fine grid
        if gamma > 0:
            x = np.arange(-5 * gamma, 5 * gamma + dw / 2, dw); ker = 1.0 / (x ** 2 + gamma ** 2); ker /= ker.sum()
            W = np.array([np.convolve(row, ker, mode='same') for row in W])
        self.q, self.lq, self.w, self.W, self.dw = q, np.log(q), w, W, dw

    def __call__(self, q, w):
        x = np.clip(np.log(np.maximum(q, self.q[0])), self.lq[0], self.lq[-1])
        iq = np.clip(np.searchsorted(self.lq, x) - 1, 0, len(self.q) - 2); tq = (x - self.lq[iq]) / (self.lq[iq + 1] - self.lq[iq])
        y = np.clip(w, 0.0, self.w[-1]) / self.dw
        iw = np.clip(y.astype(int), 0, len(self.w) - 2); tw = y - iw
        W = self.W
        r = W[iq, iw] * (1 - tq) * (1 - tw) + W[iq + 1, iw] * tq * (1 - tw) + W[iq, iw + 1] * (1 - tq) * tw + W[iq + 1, iw + 1] * tq * tw
        return np.where((w > 0) & (w < self.w[-1]), r, 0.0)


# ---------------------------------------------------------------------------------------------------------------- pair spectrum
def oh_key(qc, nd=4):
    """Cubic-symmetry key of Cartesian q (sorted absolute components, rounded)."""
    return tuple(np.round(np.sort(np.abs(qc))[::-1], nd))


def pair_spectrum(E, V, nv, cbm, scissor, Qv, w_edges, f_edges, keys_of_disp, rep_disp):
    """S[key, w_bin, f_bin]: band pair spectrum for every symmetry-distinct grid displacement (representative rep_disp[key]),
    resolved in the created-electron share f = E_e / (w - E_g) of the excess. E (N,N,N,nw) eV (Wannier, absolute), V eigenvectors,
    scissor added to every interband energy."""
    N = E.shape[0]; nw = E.shape[-1]
    Ev = E[..., :nv].reshape(-1, nv); Vv = V[..., :nv].reshape(-1, nw, nv)
    S = np.zeros((len(rep_disp), len(w_edges) - 1, len(f_edges) - 1))
    Egw = cbm - E[..., :nv].max() + scissor
    for t, d in enumerate(rep_disp):
        Ec = np.roll(E[..., nv:], shift=(-d[0], -d[1], -d[2]), axis=(0, 1, 2)).reshape(-1, nw - nv)      # e_c(k + q)
        Vc = np.roll(V[..., nv:], shift=(-d[0], -d[1], -d[2]), axis=(0, 1, 2)).reshape(-1, nw, nw - nv)
        rho2 = np.abs(np.einsum('kmc,kmv->kcv', np.conj(Vc), Vv)) ** 2                                  # (k, c, v)
        w = (Ec[:, :, None] - Ev[:, None, :]) + scissor
        Ee = (Ec - cbm)[:, :, None] * np.ones_like(w)
        f = np.clip(Ee / np.maximum(w - Egw, 1e-6), 0, 1 - 1e-9)
        H, _, _ = np.histogram2d(w.ravel(), f.ravel(), bins=[w_edges, f_edges], weights=rho2.ravel())
        S[t] = H
    return S


# --------------------------------------------------------------------------------------------------------------- per-state rate
class BandRate:
    """Holds the Wannier bands on an N^3 grid and evaluates per-state rates and collision distributions for several W variants."""
    def __init__(self, model, N, loss_args, Eg, nv=4):
        self.N, self.nv = N, nv
        kf = grid_frac(N)
        E, V = tb_bands(model, kf)
        nw = E.shape[-1]
        self.E = E.reshape(N, N, N, nw); self.V = V.reshape(N, N, N, nw, nw)
        self.recip = model['recip']; self.Omega = abs(np.linalg.det(model['A']))
        self.Qv, self.Qn = min_image(N, self.recip)
        self.vbm = self.E[..., :nv].max(); self.cbm = self.E[..., nv:].min()
        self.Eg = Eg; self.scissor = Eg - (self.cbm - self.vbm)
        self.sets = {0: (self.E[..., nv:] - self.cbm, self.V[..., nv:]), 1: (self.vbm - self.E[..., :nv], self.V[..., :nv])}
        dV = (2 * np.pi) ** 3 / (N ** 3 * self.Omega); qc = (3 * dV / (4 * np.pi)) ** (1 / 3)
        kern = 4 * np.pi / np.maximum(self.Qn, 1e-12) ** 2 * dV / (2 * np.pi) ** 3
        kern[0, 0, 0] = 16 * np.pi ** 2 * qc / (2 * np.pi) ** 3
        self.kern = kern; self.qeval = self.Qn.copy(); self.qeval[0, 0, 0] = 0.5 * qc
        self.loss_args = loss_args
        self.A = None

    def set_direction_factor(self, A_disp_w, w_edges):
        """A_disp_w: (N,N,N, n_w) anisotropy factor on w bins (1 above W_DIR_MAX)."""
        self.A, self.Aw = A_disp_w, w_edges

    def state(self, kind, idx, n, losses):
        """For carrier kind at grid idx, band n: per-variant (rate 1/s, w array, |q| array, weights) over final states."""
        Ek, Vk = self.sets[kind]
        e0 = Ek[idx[0], idx[1], idx[2], n]
        sh = (-idx[0], -idx[1], -idx[2])
        Ef = np.roll(Ek, shift=sh, axis=(0, 1, 2))
        Vr = np.roll(Vk, shift=sh, axis=(0, 1, 2))
        v0 = Vk[idx[0], idx[1], idx[2], :, n]
        M2 = np.abs(np.einsum('xyzmb,m->xyzb', np.conj(Vr), v0)) ** 2
        w = e0 - Ef
        q = np.broadcast_to(self.qeval[..., None], w.shape)
        base = 2 * self.kern[..., None] * M2
        out = {}
        for name, (L, use_dir) in losses.items():
            Wq = L(q, w)
            if use_dir and self.A is not None:
                ib = np.clip(np.searchsorted(self.Aw, w) - 1, 0, self.A.shape[-1] - 1)
                Afac = np.take_along_axis(np.broadcast_to(self.A[..., None, :], w.shape + (self.A.shape[-1],)), ib[..., None], -1)[..., 0]
                Wq = Wq * np.where(w <= W_DIR_MAX, Afac, 1.0)
            g = base * Wq
            out[name] = (float(g.sum() / AU_T), g)
        return e0, w, q, out


# ------------------------------------------------------------------------------------------------------------------ cascade use
class BandTables:
    """Tables built by src/analysis/ii_band_build.py, for CascadeELF(band_tables=..., band_variant=...).
    rate(kind, variant) -> (E, Gamma); sample_loss(E, kind, variant, rng) -> (w, qbin); sample_split(w, qbin, rng) -> (E_e, E_h);
    first_ratio(kind) -> (E, R)."""
    def __init__(self, path):
        d = np.load(path, allow_pickle=True)
        self.d = d
        self.E_sh = d['E_shell']; self.w_edges = d['w_edges']; self.q_edges = d['q_edges']; self.f_edges = d['f_edges']
        self.variants = list(d['variants'])
        self.Eg = float(d['Eg'])
        self.split_cdf = None
        S = d['split_wq_f']                                                     # (w_bin, q_bin, f_bin)
        c = np.cumsum(S, -1); tot = c[..., -1:]
        self.split_ok = tot[..., 0] > 0
        self.split_cdf = c / np.where(tot > 0, tot, 1.0)
        Sw = S.sum(1); cw = np.cumsum(Sw, -1); self.split_w_ok = cw[:, -1] > 0
        self.split_w_cdf = cw / np.where(cw[:, -1:] > 0, cw[:, -1:], 1.0)

    def rate(self, kind, variant):
        return self.E_sh, self.d[f'rate_{variant}_{kind}']

    def first_ratio(self, kind):
        return self.d[f'first_E_{kind}'], self.d[f'first_R_{kind}']

    def sample_loss(self, en, kind, variant, rng):
        """w (eV) and |q| bin of an ionizing collision for carriers at energies en (array) of one kind; NaN where outside the table."""
        H = self.d[f'loss_{variant}_{kind}']                                    # (E_shell, w_bin, q_bin)
        nE, nw_, nq = H.shape
        flat = H.reshape(nE, -1); c = np.cumsum(flat, 1); tot = c[:, -1]
        i = np.clip(np.round((en - self.E_sh[0]) / (self.E_sh[1] - self.E_sh[0])).astype(int), 0, nE - 1)
        ok = (tot[i] > 0) & (en <= self.E_sh[-1] + 0.5 * (self.E_sh[1] - self.E_sh[0]))
        u = rng.random(len(en)) * np.where(ok, tot[i], 1.0)
        j = np.array([np.searchsorted(c[ii], uu) for ii, uu in zip(i, u)])
        j = np.clip(j, 0, flat.shape[1] - 1)
        iw, iq = np.unravel_index(j, (nw_, nq))
        wc = 0.5 * (self.w_edges[iw] + self.w_edges[iw + 1]) + (rng.random(len(en)) - 0.5) * np.diff(self.w_edges)[iw]
        w = np.where(ok, np.minimum(wc, en), np.nan)
        return w, np.where(ok, iq, -1)

    def sample_split(self, w, qbin, rng):
        """Electron and hole kinetic energies of the pair created with loss w at |q| bin qbin (-1: q-averaged); JDOS fallback flagged
        by NaN when the table has no weight (w beyond the band window)."""
        iw = np.clip(np.searchsorted(self.w_edges, w) - 1, 0, len(self.w_edges) - 2)
        u = rng.random(len(w))
        f = np.full(len(w), np.nan)
        for t in range(len(w)):
            if qbin[t] >= 0 and self.split_ok[iw[t], qbin[t]]:
                cdf = self.split_cdf[iw[t], qbin[t]]
            elif self.split_w_ok[iw[t]]:
                cdf = self.split_w_cdf[iw[t]]
            else:
                continue
            k = min(int(np.searchsorted(cdf, u[t])), len(cdf) - 1)
            f[t] = self.f_edges[k] + rng.random() * (self.f_edges[k + 1] - self.f_edges[k])
        ex = np.maximum(w - self.Eg, 0.0)
        return f * ex, (1 - f) * ex
