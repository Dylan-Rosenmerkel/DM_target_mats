"""Full-band Monte Carlo of the electron-hole pair cascade (item g of docs/theory/yield_model_next.md): SCAFFOLD.

The production cascade (dmtargets.ionization.CascadeELF) follows carrier ENERGIES only; momentum enters through BZ-averaged factors
(the momentum-conserving threshold, dmtargets.ii_kspace). Here every carrier is a Bloch state (band n, k on the full N^3 DFT grid,
kinetic energy E) and every collision conserves crystal momentum:

  * impact ionization: per-state rate  Gamma_ii(n,k) = Gamma_ee(E) * Phi(k, E - Eg) / (Phi_rk(E - Eg) r_inf)
      (Gamma_ee: the loss-function rate of CascadeELF at that energy; Phi: momentum- and energy-conserving three-particle final-state
      density with the screened-Coulomb |M|^2, ii_kspace.phase_space; normalised like ii_kspace.rate_factor so that the rate matches
      the loss-function rate well above threshold). Final states are SAMPLED with momentum conservation: the primary's new state
      (k2, E2) with weight V(k1 - k2) P(k1 - k2, E1 - Eg - E2), then the pair (k3 in the conduction band, kh = q - k3 in the valence
      band) with weight H(q - k3, E' - E3);
  * phonons: emission / absorption with rates from energy tables (dmtargets.eph.energy_tables or deformation_potential_tables);
      the final state is drawn uniformly among the states at E -/+ hw (isotropic; replace with the q-resolved g of dmtargets.eph
      when the per-state couplings are available);
  * first pair: a transition k_v -> k_v + q with q from the deposit (vertical for photons; DM light/heavy as dmtargets.first_pair).

Status: functional on small grids (per-carrier Python loop; N <= ~20); validated on parabolic bands (no second pair below the
momentum-conserving threshold; energy conserved). To decide whether it is worth production use, compare it with CascadeELF +
ii_factor on Si against the Lewis 2025 data (if the two agree, the energy-only cascade with factors is sufficient).
"""
from __future__ import annotations

import numpy as np

from .ii_kspace import phase_space, suppression, rate_factor, coulomb_grid


class FullBandMC:
    def __init__(self, E, nval, Eg, gamma_ee, phonons, recip=None, q0=0.5, de=0.025, emax=4.0, first='vertical', seed=3,
                 tol=None, max_events=20000):
        """E: (N, N, N, nb) band energies (grid order); gamma_ee: {kind: (E, rate 1/s)} loss-function ionization rates (e.g. from
        CascadeELF.gamma_ee on its grid); phonons: {kind: (E, Gamma_em, Gamma_ab, hw)} (dmtargets.eph tables)."""
        N = E.shape[0]
        self.N, self.Eg, self.de, self.first = N, float(Eg), float(de), first
        self.rng = np.random.default_rng(seed)
        vbm, cbm = E[..., :nval].max(), E[..., nval:].min()
        self.Ec = (E[..., nval:] - cbm).reshape(N ** 3, -1)
        self.Eh = (vbm - E[..., :nval]).reshape(N ** 3, -1)            # at the VALENCE momentum kv
        # hole momentum kh = -kv: re-index the hole energies by kh
        idx = np.indices((N, N, N)).reshape(3, -1).T
        self.idx = idx
        neg = (-idx) % N
        self.Ehh = self.Eh[(neg[:, 0] * N + neg[:, 1]) * N + neg[:, 2]]  # hole kinetic energy at hole momentum kh
        ps = phase_space(self.Ec.reshape(N, N, N, -1), self.Eh.reshape(N, N, N, -1), de=de, emax=emax, recip=recip, q0=q0)
        s = suppression(ps, Eg=Eg, Emax=Eg + emax, smooth=2.5 * de)
        f = rate_factor(s)
        n_top = max(3, int(0.2 * len(s['E'])))
        self.rinf = {0: max(np.mean(s['r_e'][-n_top:]), 1e-300), 1: max(np.mean(s['r_h'][-n_top:]), 1e-300)}
        self.Phi = {0: ps['Phi_e'].reshape(N ** 3, -1), 1: ps['Phi_h'].reshape(N ** 3, -1)}
        self.Prk = {0: ps['Phi_rk_e'], 1: ps['Phi_rk_h']}
        sh = ps['C'].shape[:3] + (3 * ps['C'].shape[3],)
        ax = (0, 1, 2, 3)
        P = np.fft.irfftn(np.fft.rfftn(ps['C'], sh, axes=ax) * np.fft.rfftn(ps['H'], sh, axes=ax), sh, axes=ax)[..., :ps['C'].shape[3]]
        V = coulomb_grid(N, recip, q0) if recip is not None else np.ones((N, N, N))
        self.VP = (np.clip(P, 0, None) * V[..., None]).reshape(N ** 3, -1)   # weight of handing momentum q and energy e to a pair
        self.Hocc = ps['H'].reshape(N ** 3, -1)
        self.gee = gamma_ee
        self.ph = phonons
        self.nE = ps['C'].shape[3]
        self.max_events = max_events
        self.tol = tol or 2 * de
        self._factor = f

    # ---- helpers
    def _kidx(self, i3):
        N = self.N
        return (i3[..., 0] % N * N + i3[..., 1] % N) * N + i3[..., 2] % N

    def _bin(self, e):
        return int(np.floor(e / self.de))

    def _rate_ii(self, kind, k, e):
        if e < self.Eg:
            return 0.0
        j = self._bin(e - self.Eg)
        if j >= self.nE:
            j = self.nE - 1
        prk = self.Prk[kind][j]
        if prk <= 0:
            return 0.0
        g = np.interp(e, *self.gee[kind])
        return float(g * self.Phi[kind][k, j] / (prk * self.rinf[kind]))

    def _ph(self, kind, e):
        Et, em, ab, hw = self.ph[kind]
        return float(np.interp(e, Et, em)), float(np.interp(e, Et, ab)), float(np.interp(e, Et, hw))

    def _random_state(self, kind, e):
        """A state of this carrier kind with kinetic energy within tol of e (uniform), or None."""
        A = self.Ec if kind == 0 else self.Ehh
        k, n = np.nonzero(np.abs(A - e) < self.tol)
        if not len(k):
            return None
        i = self.rng.integers(len(k))
        return int(k[i]), int(n[i]), float(A[k[i], n[i]])

    # ---- impact ionization final state, momentum conserving
    def _ionize(self, kind, k1, e1):
        A = self.Ec if kind == 0 else self.Ehh
        J = self._bin(e1 - self.Eg)
        k2s, n2s = np.nonzero(A <= e1 - self.Eg)
        if not len(k2s):
            return None
        e2 = A[k2s, n2s]
        q = self._kidx(self.idx[k1][None, :] - self.idx[k2s])
        rest = J - (e2 / self.de).astype(int)
        m = max(1, int(round(self.tol / self.de)))                      # bin window: the grid energies are discrete
        w = sum(self.VP[q, np.clip(rest + d, 0, self.nE - 1)] * ((rest + d >= 0) & (rest + d < self.nE)) for d in range(-m, m + 1))
        if w.sum() <= 0:
            return None
        i = self.rng.choice(len(w), p=w / w.sum())
        k2, n2, E2, qi = int(k2s[i]), int(n2s[i]), float(e2[i]), int(q[i])
        Ep = e1 - self.Eg - E2                                          # energy of the created pair (kinetic)
        k3s, n3s = np.nonzero(self.Ec <= Ep)
        if not len(k3s):
            return None
        e3 = self.Ec[k3s, n3s]
        kh = self._kidx(self.idx[qi][None, :] - self.idx[k3s])
        hb = ((Ep - e3) / self.de).astype(int)
        w3 = sum(self.Hocc[kh, np.clip(hb + d, 0, self.nE - 1)] * ((hb + d >= 0) & (hb + d < self.nE)) for d in range(-m, m + 1))
        if w3.sum() <= 0:
            return None
        j = self.rng.choice(len(w3), p=w3 / w3.sum())
        k3, n3, E3, khj = int(k3s[j]), int(n3s[j]), float(e3[j]), int(kh[j])
        nh = int(np.argmin(np.abs(self.Ehh[khj] - (Ep - E3))))
        Eh = Ep - E3                                                    # exact energy conservation (bin-level momentum match)
        return (k2, n2, E2), (k3, n3, E3), (khj, nh, max(Eh, 0.0))

    # ---- first pair
    def _first_pair(self, Ex):
        N = self.N
        if self.first == 'vertical':
            q = np.zeros(3, int)
        else:
            q = self.rng.integers(0, N, 3) if self.first == 'heavy' else np.array(self.rng.integers(-1, 2, 3))
        kv = np.arange(N ** 3)
        kc = self._kidx(self.idx[kv] + q)
        tot = self.Ec[kc][:, :, None] + self.Eh[kv][:, None, :]
        a, b, c = np.nonzero(np.abs(tot - Ex) < self.tol)
        if not len(a):
            return None
        i = self.rng.integers(len(a))
        kvi, nc, nv = int(kv[a[i]]), int(b[i]), int(c[i])
        Ee = float(self.Ec[kc[a[i]], nc]); scale = Ex / max(tot[a[i], nc, nv], 1e-12)
        khm = int(self._kidx(-self.idx[kvi][None, :])[0])
        return (0, int(kc[a[i]]), nc, Ee * scale), (1, khm, nv, float(self.Eh[kvi, nv]) * scale)

    def pairs(self, E, n_events):
        """Number of pairs for n_events deposits of energy E (same interface as CascadeMC.pairs)."""
        out = np.zeros(n_events, int)
        if E < self.Eg:
            return out
        for ev in range(n_events):
            fp = self._first_pair(E - self.Eg)
            if fp is None:
                out[ev] = 1
                continue
            stack = [fp[0], fp[1]]; n = 1; steps = 0
            while stack and steps < self.max_events:
                kind, k, b, e = stack.pop(); steps += 1
                while e >= self.Eg and steps < self.max_events:
                    steps += 1
                    gi = self._rate_ii(kind, k, e)
                    gem, gab, hw = self._ph(kind, e)
                    gem = gem if e >= hw else 0.0
                    tot = gi + gem + gab
                    if tot <= 0:
                        break
                    u = self.rng.random() * tot
                    if u < gi:
                        r = self._ionize(kind, k, e)
                        if r is None:
                            break
                        (k2, n2, E2), (k3, n3, E3), (kh, nh, Eh) = r
                        n += 1
                        stack.append((0, k3, n3, E3)); stack.append((1, kh, nh, Eh))
                        k, b, e = k2, n2, E2
                    else:
                        e_new = e - hw if u < gi + gem else e + hw
                        st = self._random_state(kind, e_new)
                        if st is None:
                            e = e_new
                        else:
                            k, b, e = st[0], st[1], e_new
            out[ev] = n
        return out
