"""Ionization yield P(n_e | E) from the material's DFT density of states: an impact-ionization cascade Monte Carlo.

Replaces the Si-rescaled P(n_e|E) tables (CCDarkSens utils/build_p100K_scaled.py, Klein-type eps = 2.67 Eg + 0.87 eV) by a model that
uses the target's own band structure, in the spirit of Ramanathan & Kurinsky, PRD 102, 063026 (2020) (the origin of CCDarkSens'
Si p100K table) and of earlier Monte Carlo pair-creation models (e.g. Alig & Bloom 1980):

1. An energy deposit E > E_g creates one electron-hole pair; the excess E - E_g is shared between the electron (above the CBM) and the
   hole (below the VBM) with probability proportional to the joint density of states g_c(E_e) g_v(E_h).
2. Each hot carrier with kinetic energy eps either (a) impact-ionizes, with probability p_ii = 1 / (1 + r), creating a new pair; the
   energy eps - E_g is shared among the three final particles in proportion to their densities of states (phase space), or (b) emits
   a phonon and loses hbar*omega_ph. A carrier stops cascading once eps < E_g (no further pair can be made).
3. n_e is the number of pairs created. Repeating this gives P(n_e | E).

Free parameter: r (phonon emission per impact-ionization attempt), calibrated so that the high-energy mean pair energy E/<n> matches a
reference (Si: 3.8 eV, the p100K value at 100 K). Transferring r between materials is an assumption (it is the ratio of phonon to
impact-ionization scattering rates); calibrate_r() can instead be fed a measured pair energy for the target when one exists.
Material inputs: the DOS (valence and conduction, from DFT, conduction band scissored to the target gap), E_g, hbar*omega_ph (a typical
optical-phonon energy, e.g. from a DFT phonon calculation).
"""
from __future__ import annotations

import numpy as np


class CascadeMC:
    def __init__(self, Ev, gv, Ec, gc, Eg, hw_ph, r, seed=1):
        """Ev, Ec: energies below the VBM / above the CBM (eV, >= 0, increasing); gv, gc: densities of states on those grids (any units)."""
        self.Ev, self.gv = np.asarray(Ev, float), np.clip(np.asarray(gv, float), 0, None)
        self.Ec, self.gc = np.asarray(Ec, float), np.clip(np.asarray(gc, float), 0, None)
        self.Eg, self.hw, self.r = float(Eg), float(hw_ph), float(r)
        self.rng = np.random.default_rng(seed)

    def g(self, kind, e):
        """DOS of carrier kind (0 electron, 1 hole) at kinetic energy e (array)."""
        return np.interp(e, self.Ec, self.gc, right=0.0) if kind == 0 else np.interp(e, self.Ev, self.gv, right=0.0)

    def _split2(self, Ex):
        """Initial pair: Ex = E - Eg split into (E_e, E_h) with weight g_c(E_e) g_v(E_h); rejection sampling, vectorised."""
        n = len(Ex); Ee = np.empty(n); out = np.zeros(n, bool)
        gmax = self.gc.max() * self.gv.max()
        while not out.all():
            idx = np.where(~out)[0]
            u = self.rng.random(len(idx)) * Ex[idx]
            w = self.g(0, u) * self.g(1, Ex[idx] - u) / gmax
            acc = self.rng.random(len(idx)) < np.maximum(w, 1e-12)
            Ee[idx[acc]] = u[acc]; out[idx[acc]] = True
        return Ee, Ex - Ee

    def _split3(self, kind, Ex):
        """Impact ionization by a carrier of `kind`: Ex = eps - Eg shared among (carrier, new e, new h) ~ g_kind g_c g_v (uniform on the
        simplex = flat phase-space measure in energy, weighted by the three DOS)."""
        n = len(Ex); res = np.empty((n, 3)); out = np.zeros(n, bool)
        gmax = max(self.gc.max(), self.gv.max()) * self.gc.max() * self.gv.max()
        for _ in range(200):
            idx = np.where(~out)[0]
            if not len(idx):
                break
            a = np.sort(self.rng.random((len(idx), 2)), axis=1)
            fr = np.stack([a[:, 0], a[:, 1] - a[:, 0], 1 - a[:, 1]], axis=1) * Ex[idx, None]
            w = np.where(kind[idx] == 0, self.g(0, fr[:, 0]), self.g(1, fr[:, 0]))
            w = w * self.g(0, fr[:, 1]) * self.g(1, fr[:, 2]) / gmax
            acc = self.rng.random(len(idx)) < np.maximum(w, 1e-12)
            res[idx[acc]] = fr[acc]; out[idx[acc]] = True
        if not out.all():                                   # fall back to an even split (very rare, near-zero DOS everywhere)
            res[~out] = Ex[~out, None] / 3.0
        return res

    def pairs(self, E, n_events):
        """Number of e-h pairs for n_events deposits of energy E (eV). Returns an int array."""
        if E < self.Eg:
            return np.zeros(n_events, int)
        Ee, Eh = self._split2(np.full(n_events, E - self.Eg))
        n = np.ones(n_events, int)
        ev = np.concatenate([np.arange(n_events)] * 2)
        en = np.concatenate([Ee, Eh]); kd = np.concatenate([np.zeros(n_events, int), np.ones(n_events, int)])
        p_ii = 1.0 / (1.0 + self.r)
        while True:
            act = en >= self.Eg
            if not act.any():
                break
            ev, en, kd = ev[act], en[act], kd[act]
            ii = self.rng.random(len(en)) < p_ii
            # phonon emission
            en = np.where(ii, en, en - self.hw)
            if ii.any():
                sp = self._split3(kd[ii], en[ii] - self.Eg)
                np.add.at(n, ev[ii], 1)
                en_ii = en.copy(); en_ii[ii] = sp[:, 0]; en = en_ii
                ev = np.concatenate([ev, ev[ii], ev[ii]]); kd = np.concatenate([kd, np.zeros(ii.sum(), int), np.ones(ii.sum(), int)])
                en = np.concatenate([en, sp[:, 1], sp[:, 2]])
        return n

    def table(self, E_grid, nmax=20, n_events=2000):
        """P(n_e | E) on E_grid, n_e = 1..nmax (rows: energies). Energies below Eg give zeros."""
        P = np.zeros((len(E_grid), nmax))
        for i, E in enumerate(E_grid):
            if E < self.Eg:
                continue
            n = self.pairs(E, n_events)
            P[i] = np.bincount(np.clip(n, 1, nmax), minlength=nmax + 1)[1:nmax + 1] / n_events
        return P

    def mean_pair_energy(self, E=50.0, n_events=4000):
        n = self.pairs(E, n_events)
        return E / n.mean(), n.var() / n.mean()              # (eps, Fano factor)


def calibrate_r(make, target_eps, E=50.0, lo=0.01, hi=50.0, tol=0.01, n_events=3000):
    """Bisection on r (log scale) so that E/<n>(E) = target_eps; make(r) -> CascadeMC."""
    for _ in range(40):
        mid = np.sqrt(lo * hi)
        eps, _ = make(mid).mean_pair_energy(E, n_events)
        if abs(eps - target_eps) < tol:
            break
        lo, hi = (mid, hi) if eps < target_eps else (lo, mid)
    return mid, eps


def dos_from_gpaw(calc, scissor=0.0, width=0.05, npts=2000, emax=25.0):
    """Valence / conduction DOS relative to the band edges from a GPAW ground state (Gaussian broadening `width`), conduction band
    shifted by `scissor` (only its reference moves; the DOS shape is kept). Returns (Ev, gv, Ec, gc, Eg_dft)."""
    nel = int(round(calc.get_number_of_electrons())); nv = nel // 2
    w = calc.get_k_point_weights()
    e = np.array([calc.get_eigenvalues(kpt=k) for k in range(len(w))])
    vbm, cbm = e[:, :nv].max(), e[:, nv:].min()
    E = np.linspace(0.0, emax, npts)

    def dos(levels, weights):
        out = np.zeros_like(E)
        for lv, wt in zip(levels, weights):
            out += wt * np.exp(-0.5 * ((E[:, None] - lv[None, :]) / width) ** 2).sum(axis=1)
        return out / (np.sqrt(2 * np.pi) * width)
    gv = dos([vbm - e[k, :nv] for k in range(len(w))], w)
    gc = dos([e[k, nv:] - cbm for k in range(len(w))], w)
    return E, gv, E, gc, float(cbm - vbm)


def write_ccdarksens_table(path, E_grid, P):
    """CCDarkSens P(n_e|E) CSV layout (data/p100K_table.csv): no header, rows 'E, P1, ..., Pk'."""
    with open(path, 'w') as f:
        for e, row in zip(E_grid, P):
            f.write(','.join([f'{e:.2f}'] + [f'{v:.6g}' for v in row]) + '\n')
    return path
