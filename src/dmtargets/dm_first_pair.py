"""First electron-hole pair of a dark-matter-electron scattering deposit in Si, with the DM kinematics (plan doc sec. 16).

Rate (dielectric formalism, dark-photon-type mediator: the DM couples to the electron density like a photon, so the medium
screens it and the loss function enters; Knapen, Kozaczuk & Lin, PRD 104, 015031 (2021); Hochberg et al., PRL 127, 151802 (2021)):
    dR / (dQ dw) ~ Q^3 |F_DM(Q)|^2 ELF(Q, w) eta(v_min(Q, w)),   v_min = Q / (2 m_chi) + w / Q,
F_DM = 1 (heavy mediator) or (alpha m_e / Q)^2 (light mediator); the DM spin (complex scalar or Dirac fermion) does not enter at
leading non-relativistic order (it changes the relic-abundance targets, not the spectrum). eta: Standard Halo Model with the
recommended conventions (Baxter et al., EPJC 81, 907 (2021)): v0 238, v_esc 544, v_E 250.5 km/s.
MOMENTUM MATCHING: v <= v_esc + v_E ~ 795 km/s means Q >= w / v_max = 0.94 1/A (w / 5 eV): a DM deposit of a few eV is never a
vertical (photon-like) transition, whatever the mediator; the light mediator piles up at Q_min(w), the heavy one extends to the
Bethe ridge Q ~ sqrt(2 m_e w). The first pair's electron/hole split at (Q, w) comes from the momentum-resolved pair spectrum
S(Q, w, f) (src/analysis/dm_pair_split.py, umklapp included).
Dark-photon ABSORPTION (bosonic DM of mass m = w) has Q = m v ~ 1e-3 w: vertical transitions, i.e. the photon first pair
(dmtargets.first_pair.OpticalSplit) in the bulk -- the case validated against the Lewis photon data (with their device).
"""
from __future__ import annotations

import numpy as np
from scipy.special import erf

C_KMS = 299792.458
ALPHA = 1 / 137.035999084; ME_EV = 510998.95; HBARC_EV_A = 1973.269804


def eta_shm(vmin_kms, v0=238.0, vesc=544.0, vE=250.5):
    """<1/v> above vmin (s/km) for the truncated Maxwellian (SHM), standard closed form."""
    v = np.asarray(vmin_kms, float)
    x, y, z = v / v0, vE / v0, vesc / v0
    Nesc = erf(z) - 2 / np.sqrt(np.pi) * z * np.exp(-z ** 2)
    a = np.where(x <= z - y, (erf(x + y) - erf(x - y)) / (2 * y) - 2 / np.sqrt(np.pi) * np.exp(-z ** 2), 0.0)
    b = np.where((x > z - y) & (x < z + y), (erf(z) - erf(x - y)) / (2 * y) - 2 / np.sqrt(np.pi) * (z + y - x) / (2 * y) * np.exp(-z ** 2), 0.0)
    return np.maximum(a + b, 0.0) / (Nesc * v0)


class DMSplit:
    """Callable Ex -> (E_e, E_h) for the cascade's first_pair: w = Ex + E_g, Q drawn from the DM kernel at w, the split from the
    pair spectrum at (Q, w). Outside the table (w > table range, or no weight): the joint-DOS split is used and counted."""
    def __init__(self, mchi_MeV, mediator, mrp, split_npz, Eg, seed=21, nQ=400, Qmax_invA=12.0, halo=None):
        self.mchi = mchi_MeV * 1e6; self.mediator = mediator; self.Eg = float(Eg)
        self.rng = np.random.default_rng(seed); self.halo = halo or {}
        q = np.asarray(mrp.q_invA); w = np.asarray(mrp.omega_eV); L = np.asarray(mrp.elf)
        self.Q = np.linspace(0.02, Qmax_invA, nQ)                              # 1/A
        lq = np.log(q)
        self._elf = lambda Qa, wv: np.array([np.interp(wv, w, np.array([np.interp(np.log(x), lq, L[:, j]) for j in range(len(w))]))
                                             for x in Qa])
        self.w_tab = w; self.q_tab = q; self.L_tab = L
        d = np.load(split_npz, allow_pickle=True)
        self.S = d['S']; self.Qe = d['Q_edges']; self.we = d['w_edges']; self.fe = d['f_edges']
        Sw = self.S.sum(2, keepdims=True)
        self.cdf = np.cumsum(self.S, 2) / np.where(Sw > 0, Sw, 1.0); self.ok = Sw[..., 0] > 0
        self._kern = {}
        self.n_fallback = 0; self.n_total = 0
        self.jdos = None                                                       # set by the caller: callable Ex -> (Ee, Eh)

    def weights(self, w):
        """Normalised p(Q | w) on self.Q (1/A) and Q_min, mean Q -- the DM kernel at deposit energy w (eV)."""
        key = round(float(w), 2)
        if key in self._kern:
            return self._kern[key]
        Qa = self.Q; QeV = Qa * HBARC_EV_A                                     # momentum in eV
        vmin = (QeV / (2 * self.mchi) + w / QeV) * C_KMS
        eta = eta_shm(vmin, **self.halo)
        F2 = np.ones_like(Qa) if self.mediator == 'heavy' else (ALPHA * ME_EV / QeV) ** 4
        iw = np.clip(np.searchsorted(self.w_tab, w), 1, len(self.w_tab) - 1)
        t = (w - self.w_tab[iw - 1]) / (self.w_tab[iw] - self.w_tab[iw - 1])
        Lw = (1 - t) * self.L_tab[:, iw - 1] + t * self.L_tab[:, iw]
        elf = np.interp(np.log(Qa), np.log(self.q_tab), Lw)
        p = Qa ** 3 * F2 * elf * eta
        tot = p.sum()
        out = (p / tot if tot > 0 else None, float(Qa[np.argmax(eta > 0)]) if (eta > 0).any() else np.inf,
               float((Qa * p).sum() / tot) if tot > 0 else np.nan)
        self._kern[key] = out
        return out

    def __call__(self, Ex):
        Ex = np.atleast_1d(np.asarray(Ex, float)); w = Ex + self.Eg
        Ee = np.full(len(Ex), np.nan); Eh = np.full(len(Ex), np.nan)
        for i, (x, ww) in enumerate(zip(Ex, w)):
            self.n_total += 1
            p, _, _ = self.weights(ww)
            iw = np.searchsorted(self.we, ww) - 1
            if p is None or iw < 0 or iw >= self.S.shape[1]:
                continue
            Qs = self.rng.choice(self.Q, p=p)
            iq = min(np.searchsorted(self.Qe, Qs) - 1, self.S.shape[0] - 1)
            if not self.ok[iq, iw]:
                continue
            k = min(int(np.searchsorted(self.cdf[iq, iw], self.rng.random())), len(self.fe) - 2)
            f = self.fe[k] + self.rng.random() * (self.fe[k + 1] - self.fe[k])
            Ee[i], Eh[i] = f * x, (1 - f) * x
        bad = np.isnan(Ee)
        if bad.any():
            self.n_fallback += int(bad.sum())
            a, b = self.jdos(Ex[bad]); Ee[bad], Eh[bad] = a, b
        return Ee, Eh
