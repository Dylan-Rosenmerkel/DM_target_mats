"""Ionization yield P(n_e | E) from the material's DFT density of states: an impact-ionization cascade Monte Carlo.

Replaces the Si-rescaled P(n_e|E) tables (CCDarkSens utils/build_p100K_scaled.py, Klein-type eps = 2.67 Eg + 0.87 eV) by a model that
uses the target's own band structure, in the spirit of Ramanathan & Kurinsky, PRD 102, 063026 (2020) (the origin of CCDarkSens'
Si p100K table) and of earlier Monte Carlo pair-creation models (e.g. Alig & Bloom 1980):

1. An energy deposit E > E_g creates one electron-hole pair; the excess E - E_g is shared between the electron (above the CBM) and the
   hole (below the VBM) with probability proportional to the joint density of states g_c(E_e) g_v(E_h).
2. Each hot carrier with kinetic energy eps >= E_th (impact-ionization threshold, >= E_g; second parameter) either (a) impact-ionizes,
   with probability p_ii = 1 / (1 + r), creating a new pair; the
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
    def __init__(self, Ev, gv, Ec, gc, Eg, hw_ph, r, seed=1, Eth=None):
        """Ev, Ec: energies below the VBM / above the CBM (eV, >= 0, increasing); gv, gc: densities of states on those grids (any units)."""
        self.Ev, self.gv = np.asarray(Ev, float), np.clip(np.asarray(gv, float), 0, None)
        self.Ec, self.gc = np.asarray(Ec, float), np.clip(np.asarray(gc, float), 0, None)
        self.Eg, self.hw, self.r = float(Eg), float(hw_ph), float(r)
        self.Eth = float(Eth) if Eth is not None else self.Eg        # carrier kinetic energy needed for impact ionization (>= Eg)
        self.rng = np.random.default_rng(seed)

    def g(self, kind, e):
        """DOS of carrier kind (0 electron, 1 hole) at kinetic energy e (array)."""
        return np.interp(e, self.Ec, self.gc, right=0.0) if kind == 0 else np.interp(e, self.Ev, self.gv, right=0.0)

    def _sir(self, w):
        """Sampling-importance-resampling: pick one of K candidates per row with probability proportional to its weight."""
        w = np.maximum(w, 0.0)
        tot = w.sum(axis=1)
        w = np.where(tot[:, None] > 0, w, 1.0)               # no DOS anywhere -> uniform among candidates
        c = np.cumsum(w, axis=1)
        u = self.rng.random(len(w)) * c[:, -1]
        return np.minimum((c < u[:, None]).sum(axis=1), w.shape[1] - 1)

    def _split2(self, Ex, K=48):
        """Initial pair: Ex = E - Eg split into (E_e, E_h) with weight g_c(E_e) g_v(E_h) (SIR over K uniform candidates)."""
        u = self.rng.random((len(Ex), K)) * Ex[:, None]
        j = self._sir(self.g(0, u) * self.g(1, Ex[:, None] - u))
        Ee = u[np.arange(len(Ex)), j]
        return Ee, Ex - Ee

    def _split3(self, kind, Ex, K=48):
        """Impact ionization by a carrier of `kind`: Ex = eps - Eg shared among (carrier, new e, new h), uniform on the simplex weighted by
        g_kind g_c g_v (SIR over K candidates)."""
        n = len(Ex)
        a = np.sort(self.rng.random((n, K, 2)), axis=2)
        fr = np.stack([a[..., 0], a[..., 1] - a[..., 0], 1 - a[..., 1]], axis=2) * Ex[:, None, None]
        g0 = np.where(kind[:, None] == 0, self.g(0, fr[..., 0]), self.g(1, fr[..., 0]))
        j = self._sir(g0 * self.g(0, fr[..., 1]) * self.g(1, fr[..., 2]))
        return fr[np.arange(n), j]

    def pairs(self, E, n_events):
        """Number of e-h pairs for n_events deposits of energy E (eV). Returns an int array.
        Each carrier step: the number of phonons emitted before the next impact-ionization event is geometric (p_ii = 1/(1+r)); if the
        carrier falls below Eg on the way it stops, otherwise it ionizes."""
        if E < self.Eg:
            return np.zeros(n_events, int)
        Ee, Eh = self._split2(np.full(n_events, E - self.Eg))
        n = np.ones(n_events, int)
        ev = np.concatenate([np.arange(n_events)] * 2)
        en = np.concatenate([Ee, Eh]); kd = np.concatenate([np.zeros(n_events, int), np.ones(n_events, int)])
        p_ii = 1.0 / (1.0 + self.r)
        while len(en):
            act = en >= self.Eth
            ev, en, kd = ev[act], en[act], kd[act]
            if not len(en):
                break
            k = self.rng.geometric(p_ii, size=len(en)) - 1          # phonons emitted before the ionization attempt
            en = en - k * self.hw
            ok = en >= self.Eth                                      # still able to ionize
            ev, en, kd = ev[ok], en[ok], kd[ok]
            if not len(en):
                break
            sp = self._split3(kd, en - self.Eg)
            np.add.at(n, ev, 1)
            ev = np.concatenate([ev, ev, ev]); kd = np.concatenate([kd, np.zeros(len(sp), int), np.ones(len(sp), int)])
            en = np.concatenate([sp[:, 0], sp[:, 1], sp[:, 2]])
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


def fit_r_eth(make, E_ref, n_ref, r_grid=None, eth_grid=None, n_events=3000):
    """Least-squares fit of (r, E_th) to a reference mean pair number <n>(E) (e.g. the Si p100K table); make(r, Eth) -> CascadeMC.
    Returns (r, Eth, rms)."""
    r_grid = np.geomspace(0.5, 60, 14) if r_grid is None else r_grid
    best = (None, None, np.inf)
    for eth in eth_grid:
        for r in r_grid:
            mc = make(r, eth)
            m = np.array([mc.pairs(E, n_events).mean() for E in E_ref])
            rms = float(np.sqrt(np.mean((m - n_ref) ** 2)))
            if rms < best[2]:
                best = (float(r), float(eth), rms)
    return best
