"""How the energy of the FIRST electron-hole pair is shared between the electron and the hole (near-threshold yield, items a and b
of docs/theory/yield_model_next.md).

The cascade (dmtargets.ionization) splits the excess E - E_g of the first pair by the joint density of states (any electron energy
with any hole energy: momentum ignored). That is right when the deposit transfers a large crystal momentum, but not otherwise:
  * a PHOTON creates the pair by a vertical transition, k_e = k_h (item a: needed for a fair comparison with photon yield data);
  * DARK MATTER transfers momentum q: the pair is (k_v -> k_v + q), so the split depends on the q distribution (item b). A heavy
    mediator samples q far beyond the Brillouin zone (crystal momentum uniform: the JDOS split is right); a light mediator
    (|F|^2 ~ 1/q^4) weights small q, i.e. nearly vertical transitions.

QSplit samples (E_e, E_h) for a given excitation energy from full-grid DFT bands (dmtargets.ii_kspace.full_grid_bands), with the
crystal-momentum transfer q drawn from a weight w(q) on the grid: 'vertical' (q = 0), 'heavy' (uniform), 'light' (w ~ |q|^-3: the
d^3q measure, 1/q^4 from the mediator and the dipole q^2 of the interband matrix element at small q), or any callable w(|q|).
Optical (and DM) matrix elements beyond that scaling are taken constant.
"""
from __future__ import annotations

import numpy as np


class QSplit:
    def __init__(self, E, nval, Eg, recip=None, mode='vertical', tol=None, seed=5, max_q=64):
        """E: (N, N, N, nb) band energies on the full grid (grid order), nval occupied bands; Eg: gap to use (scissor);
        recip: 3x3 reciprocal cell (rows, 1/A, with 2 pi) for |q| (needed for 'light'); tol: energy window (eV) for matching the
        excitation energy (default: max(0.03, 2.5 x the grid spacing of transition energies))."""
        N = E.shape[0]
        self.N, self.Eg, self.mode = N, float(Eg), mode
        vbm, cbm = E[..., :nval].max(), E[..., nval:].min()
        self.Ec = (E[..., nval:] - cbm).reshape(N ** 3, -1)          # electron kinetic energies per k (flattened)
        self.Eh = (vbm - E[..., :nval]).reshape(N ** 3, -1)          # hole kinetic energies at the VALENCE momentum
        self.rng = np.random.default_rng(seed)
        self.tol = tol
        idx = np.indices((N, N, N)).reshape(3, -1).T                  # grid index of each flattened k
        self.idx = idx
        if mode == 'vertical':
            self.qs = [(np.zeros(3, int), 1.0)]
        else:
            i = np.fft.fftfreq(N) * N
            qg = np.array(np.meshgrid(i, i, i, indexing='ij')).reshape(3, -1).T.astype(int)
            if mode == 'heavy':
                w = np.ones(len(qg))
            else:
                if recip is None:
                    raise ValueError("QSplit: mode 'light' or a callable weight needs recip (reciprocal cell)")
                qc = (qg / N) @ np.asarray(recip)
                qn = np.linalg.norm(qc, axis=1)
                qn[qn == 0] = 0.5 * np.min(qn[qn > 0])                  # q = 0 cell: half the smallest grid |q|
                w = qn ** -3.0 if mode == 'light' else np.asarray(mode(qn), float)
            if max_q is not None and len(qg) > max_q:                   # light: keep the max_q highest-weight (smallest) q;
                if mode == 'heavy':                                     # heavy: a random subset (uniform weights)
                    keep = self.rng.choice(len(qg), size=max_q, replace=False)
                else:
                    keep = np.argsort(-w)[:max_q]
                qg, w = qg[keep], w[keep]
            self.qs = list(zip(qg, w / w.sum()))
        self._tables = {}

    def _pairs_q(self, q):
        """All (E_e, E_h, E_tot) for transitions k_v -> k_v + q on the grid (E_tot includes Eg)."""
        N = self.N
        kc = (self.idx + q) % N
        jc = (kc[:, 0] * N + kc[:, 1]) * N + kc[:, 2]
        Ee = self.Ec[jc][:, :, None]                                   # (Nk, nc, 1)
        Eh = self.Eh[:, None, :]                                       # (Nk, 1, nv)
        Ee, Eh = np.broadcast_arrays(Ee, Eh)
        return Ee.ravel(), Eh.ravel()

    def sample(self, Ex, n=None):
        """(E_e, E_h) for excess energies Ex = E - Eg (array). Each value: draw q by its weight, then a transition at that q whose
        E_e + E_h is within tol of Ex (Gaussian-weighted); falls back to splitting Ex in the proportions of the nearest transition."""
        Ex = np.atleast_1d(np.asarray(Ex, float))
        out_e = np.empty_like(Ex); out_h = np.empty_like(Ex)
        qi = self.rng.choice(len(self.qs), size=len(Ex), p=np.array([w for _, w in self.qs]))
        for j in np.unique(qi):
            sel = np.nonzero(qi == j)[0]
            if j not in self._tables:
                Ee, Eh = self._pairs_q(self.qs[j][0])
                s = Ee + Eh; o = np.argsort(s)
                self._tables[j] = (Ee[o], Eh[o], s[o])
            Ee, Eh, s = self._tables[j]
            tol = self.tol or max(0.03, 2.5 * np.median(np.diff(s[: min(len(s), 2000)])) if len(s) > 1 else 0.03)
            for i in sel:
                x = Ex[i]
                lo, hi = np.searchsorted(s, [x - 3 * tol, x + 3 * tol])
                if hi > lo:
                    wts = np.exp(-0.5 * ((s[lo:hi] - x) / tol) ** 2); wts /= wts.sum()
                    m = lo + self.rng.choice(hi - lo, p=wts)
                else:
                    m = int(np.clip(np.searchsorted(s, x), 0, len(s) - 1))
                tot = max(s[m], 1e-12)
                out_e[i] = x * Ee[m] / tot; out_h[i] = x - out_e[i]       # rescale to the exact excess energy
        return out_e, out_h

    def __call__(self, Ex):
        return self.sample(Ex)


class OpticalSplit:
    """Photon first-pair split from dipole-weighted direct transitions (table from src/analysis/si_optical_split.py):
    P(E_e, E_h | hw) ~ sum w_k |p_cv|^2 L(E_e + E_h + E_g - hw), L a Gaussian of width max(tol, gamma) where gamma is the summed
    electron + hole lifetime width (phonon collision broadening, temperature dependent; 0 = none). weight='flat' drops |p_cv|^2
    (= QSplit 'vertical' on this grid), for isolating the matrix-element effect. The sampled split is rescaled to the exact excess."""

    def __init__(self, path, Eg, gamma=0.0, weight='optical', tol=0.03, seed=5):
        z = np.load(path)
        self.Ee, self.Eh = z['Ee'], z['Eh']
        self.w = z['w_opt'] if weight == 'optical' else z['w_flat']
        s = self.Ee + self.Eh; o = np.argsort(s)
        self.Ee, self.Eh, self.w, self.s = self.Ee[o], self.Eh[o], self.w[o], s[o]
        self.Eg, self.width = float(Eg), max(float(tol), float(gamma))
        self.rng = np.random.default_rng(seed)

    def sample(self, Ex):
        Ex = np.atleast_1d(np.asarray(Ex, float))
        oe = np.empty_like(Ex); oh = np.empty_like(Ex)
        cache = {}
        for i, x in enumerate(Ex):
            key = round(float(x), 4)
            if key not in cache:
                lo, hi = np.searchsorted(self.s, [x - 4 * self.width, x + 4 * self.width])
                if hi <= lo:
                    if x > self.s[-1] + 4 * self.width and not getattr(self, '_warned_beyond', False):
                        # beyond the transition table: the single top entry is rescaled (not a physical split). 2026-12-18.
                        import warnings
                        warnings.warn(f'OpticalSplit: excess {x:.2f} eV beyond the table (max E_e+E_h {self.s[-1]:.2f} eV); '
                                      'split taken from the top entry, unphysical', RuntimeWarning)
                        self._warned_beyond = True
                    m = int(np.clip(np.searchsorted(self.s, x), 0, len(self.s) - 1)); cache[key] = (np.array([m]), np.array([1.0]))
                else:
                    p = self.w[lo:hi] * np.exp(-0.5 * ((self.s[lo:hi] - x) / self.width) ** 2)
                    cache[key] = (np.arange(lo, hi), p / p.sum() if p.sum() > 0 else np.full(hi - lo, 1.0 / (hi - lo)))
            idx, p = cache[key]
            m = idx[self.rng.choice(len(idx), p=p)]
            tot = max(self.s[m], 1e-12)
            oe[i] = x * self.Ee[m] / tot; oh[i] = x - oe[i]
        return oe, oh

    def __call__(self, Ex):
        return self.sample(Ex)
