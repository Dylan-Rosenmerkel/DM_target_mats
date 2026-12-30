"""Full-band (state-resolved) walk of the electron-hole pair cascade in Si (registry item 15).

The production cascade (dmtargets.ionization.CascadeELF) follows carrier ENERGIES: at energy E every process has its shell-averaged
rate. Here, below E_fb (default 6.9 eV kinetic), every carrier occupies a Bloch state s = (n, k) of the Gamma-centred N^3 grid and
every rate is that state's own:

  impact ionization  Gamma_ii(s) = exact per-state rate (src/analysis/fb_ii_states.py: GW-form sum over final states s' = (n', k-q)
                     and umklapp G with the chain's loss function) x common(E) (exchange f_x and full-W ratio: the SAME factor the
                     central cascade applies, mc.ii_split[kind]['common']); the event samples the EXACT final state: the primary
                     goes to s' (k' rotated into the frame of s by the point-group operation that maps the irreducible state onto
                     s), the created pair has energy w and momentum Q = |q + G|, and its electron/hole split comes from the
                     momentum-resolved pair spectrum S(Q, w, f) (src/analysis/dm_pair_split.py; same table as the DM first pair).
  phonons            per-state, mode-resolved EPW emission / absorption rates at T (dft/Si_epw/run_si_epw_hot_conv.sh with the
                     grid's irreducible k list): Gamma_em,nu(s) = (n_nu + 1) 2 Im Sigma_nu(1 K) / hbar,
                     Gamma_ab,nu(s) = 2 Im Sigma_nu(T) / hbar - Gamma_em,nu(s); energy change -+ hw_nu (branch mean).
                     LANDING (the state after a phonon event): EPW gives out-scattering rates, not the k -> k' matrix. The minimal
                     model that obeys microscopic reversibility is the separable coupling |g_ss'|^2 ~ a(s) a(s'), for which the
                     probability to land in s' (within the energy window) is proportional to a(s') ~ Gamma_nu(s') ('micro',
                     default). Then, at fixed energy, the time-averaged occupation is uniform over states, as equilibrium requires.
                     'uniform' (every state equally likely, the usual full-band MC choice of Fischetti and co-workers) violates
                     that balance when the out-scattering rates differ between states; it is kept as a model-form variant.
  carriers born      (secondaries, first pair) take a state uniformly among those at their energy: their momentum is not
                     resolved by S(Q, w, f) (the first-event k memory of the energy-only model is therefore not included here).
Above E_fb the walk is the central energy-only cascade, event by event (same rates, same collision sampling), so the two models
differ only below E_fb, the region that sets the pair-creation energy (docs/theory/dm_bulk_physics_2026-12-17.md sec. 8e).
Energies are carried continuously; a state is chosen among grid states within +-delta of the carrier's energy and the per-state
ii rate is corrected by the shell-mean ratio <Gamma>(E) / <Gamma>(E_s) for the small offset E - E_s.

Validation ladder (each step switches on one physics effect; step 0 must reproduce CascadeELF statistically):
  0  ii='cascade', ph='shell', landing='uniform', final='cascade'   walk mechanics only
  1  ii='shell'      exact N-grid shell-mean ii rate (vs the cascade's N16/N20 sample + blend)
  2  final='exact'   exact final states (primary s', pair Q, w -> S(Q, w, f) split)
  3  ph='state'      per-state, mode-resolved EPW phonon rates (landing uniform)
  4  landing='micro' microreversible landing
  5  ii='state'      per-state exact ii rates (the full model)
"""
from __future__ import annotations

import json
import numpy as np

HBAR_EVS = 6.582119569e-16
KB_EV = 8.617333262e-5


class FullBandWalk:
    def __init__(self, mc, fb_npz, elself_1K, elself_T, hw_modes, split_npz, T=135.0, E_fb=6.9, delta=0.05,
                 ii='state', ph='state', landing='micro', final='exact', born='uniform', seed=1, epw_klist=None, epw_vbm_rel=-0.3,
                 a_A=5.431, first_k=False, qp_maps=None):
        self.mc = mc; self.Eg = float(mc.Eg); self.Eth = max(float(mc.Eg), float(getattr(mc, 'Eth', mc.Eg)))
        self.qp_maps = qp_maps          # G0W0 bands (dmtargets.qp_bands.qp_maps()): per-state EPW rates / m'(x_PBE); fb_npz must be QP
        self.E_fb, self.delta = float(E_fb), float(delta)
        self.ii_mode, self.ph_mode, self.landing, self.final, self.born = ii, ph, landing, final, born
        self.rng = np.random.default_rng(seed)
        d = np.load(fb_npz, allow_pickle=True)
        self.meta = json.loads(str(d['meta']))
        self.kf = d['kf']; self.irr = d['irr']; self.op = d['op']; self.perm = d['perm']
        self.Ekin = {0: np.asarray(d['E_e'], float), 1: np.asarray(d['E_h'], float)}
        self.nk = len(self.kf); self.nb = {0: self.Ekin[0].shape[1], 1: self.Ekin[1].shape[1]}
        # ---- exact per-state ii rates (irreducible) -> full grid; degenerate groups at a k share the mean rate and pooled draws
        kind_s, k_s, b_s = d['kind'], d['k'], d['band']
        self.rate_s = np.asarray(d['rate'], float)
        self.draw = dict(j=d['draw_j'], b=d['draw_b'], Q=d['draw_Q'], w=d['draw_w'])
        self.row = {}; self.Rii = {}
        for kind in (0, 1):
            row = np.full((self.nk, self.nb[kind]), -1, int)
            sel = np.nonzero(kind_s == kind)[0]
            row[k_s[sel], b_s[sel]] = sel
            R = np.zeros((self.nk, self.nb[kind]))
            R[k_s[sel], b_s[sel]] = self.rate_s[sel]
            # degenerate-group means at the representatives
            grp = np.full((self.nk, self.nb[kind], 6), -1, int)
            for k in np.unique(k_s[sel]):
                e = self.Ekin[kind][k]
                for b in range(self.nb[kind]):
                    mem = np.nonzero((np.abs(e - e[b]) < 2e-3) & (row[k] >= 0))[0]
                    if len(mem):
                        R[k, b] = R[k, mem].mean() if row[k, b] >= 0 else R[k, b]
                        grp[k, b, :min(len(mem), 6)] = row[k, mem[:6]]
            self.row[kind] = grp[self.irr]                                 # (nk, nb, 6) rows of the group at the representative
            self.Rii[kind] = R[self.irr]                                   # rates are point-group invariant
        # shell-mean exact rate per kind on a fine energy grid (star-weighted = full grid) for the E - E_s correction and 'shell'
        self.Egrid = np.arange(0.0, 7.5, 0.05)
        self.Rmean = {}
        for kind in (0, 1):
            e = self.Ekin[kind].ravel(); r = self.Rii[kind].ravel()
            idx = np.digitize(e, self.Egrid) - 1; ok = (idx >= 0) & (idx < len(self.Egrid)) & (e <= 7.0)
            num = np.bincount(idx[ok], r[ok], minlength=len(self.Egrid)); den = np.bincount(idx[ok], minlength=len(self.Egrid))
            m = np.where(den > 0, num / np.maximum(den, 1), np.nan)
            good = np.isfinite(m) & (m > 0)
            lm = np.interp(self.Egrid, self.Egrid[good], np.log(m[good])) if good.any() else np.full(len(self.Egrid), -np.inf)
            # light smoothing (3 bins) of the log mean: the grid shells are discrete
            self.Rmean[kind] = np.exp(np.convolve(np.pad(lm, 1, mode='edge'), np.ones(3) / 3, 'valid'))
        # ---- common factor (exchange x full-W) exactly as in the central cascade
        self.common = {}
        for kind in (0, 1):
            sp = getattr(mc, 'ii_split', {}).get(kind)
            self.common[kind] = (np.interp(self.Egrid, mc._grid, sp['common']) if sp is not None and np.ndim(sp['common'])
                                 else np.full(len(self.Egrid), float(sp['common']) if sp is not None else 1.0))
        # ---- phonons
        self.hw = np.asarray(hw_modes, float); nm = len(self.hw)
        nB = 1.0 / np.expm1(np.maximum(self.hw, 1e-6) / (KB_EV * T))
        self.Gem = {k: np.zeros((self.nk, self.nb[k], nm)) for k in (0, 1)}
        self.Gab = {k: np.zeros((self.nk, self.nb[k], nm)) for k in (0, 1)}
        if elself_1K is None:
            if ph != 'shell':
                raise ValueError("per-state phonon rates need the EPW files (or ph='shell')")
            self.epw_check = None
        else:
            self.epw_check = self._load_epw(elself_1K, elself_T, nB, epw_klist, epw_vbm_rel, a_A)
        # ---- energy-sorted state lists and landing cumulants per kind (and per mode)
        self.order, self.Es, self.cum, self.cum_u = {}, {}, {}, {}
        for kind in (0, 1):
            e = self.Ekin[kind].ravel(); o = np.argsort(e)
            self.order[kind] = o; self.Es[kind] = e[o]
            Wl = (self.Gem[kind] + self.Gab[kind]).reshape(-1, nm)[o]
            if landing == 'uniform':
                Wl = np.ones_like(Wl)
            self.cum[kind] = np.vstack([np.zeros((1, nm)), np.cumsum(Wl, 0)])
            self.cum_u[kind] = np.arange(len(o) + 1, dtype=float)
        # ---- pair spectrum S(Q, w, f) for the created pair's split
        t = np.load(split_npz, allow_pickle=True)
        S = t['S']; self.Qe, self.we, self.fe = t['Q_edges'], t['w_edges'], t['f_edges']
        Sw = S.sum(2, keepdims=True)
        self.cdf = np.cumsum(S, 2) / np.where(Sw > 0, Sw, 1.0); self.Sok = Sw[..., 0] > 0
        self.n_split_fallback = 0; self.n_split = 0
        self.stats = dict(ii_fb=0, ph_fb=0, ii_hi=0, ph_hi=0, window_widened=0, first_k=0, first_k_fallback=0)
        # k-resolved photon first pair: vertical transitions (k, v) -> (k, c) weighted by |p_vc|^2 / 3 and the OpticalSplit
        # broadening (Gaussian, width max(tol, gamma_e + gamma_h)); replaces the energy-only first-event boost (explicit k memory)
        self.first_k = bool(first_k)
        if self.first_k:
            if 'P2' not in d.files:
                raise ValueError('first_k needs the optical strengths P2 in the fb_ii file')
            P2 = np.asarray(d['P2'], float)                                     # (nk, nv, nc)
            kk, vv, cc = np.meshgrid(np.arange(self.nk), np.arange(P2.shape[1]), np.arange(P2.shape[2]), indexing='ij')
            self.tr_k, self.tr_v, self.tr_c = kk.ravel(), vv.ravel(), cc.ravel()
            self.tr_Ee = self.Ekin[0][self.tr_k, self.tr_c]; self.tr_Eh = self.Ekin[1][self.tr_k, self.tr_v]
            self.tr_w = P2.ravel()

    # ------------------------------------------------------------------------------------------------------------------------------
    def _load_epw(self, f1, fT, nB, klist, vbm_rel, a_A):
        from dmtargets.eph import read_elself
        from ase.build import bulk
        c, h = read_elself(f1), read_elself(fT)
        if len(c['E']) != len(h['E']) or not np.allclose(c['E'], h['E'], atol=1e-6):
            raise ValueError('EPW 1 K and T files hold different states')
        kl = np.loadtxt(klist, skiprows=1)[:, :3]                              # QE crystal coordinates (ibrav=2 basis)
        a1, a2, a3 = np.array([[-1, 0, 1], [0, 1, 1], [-1, 1, 0]]) * a_A / 2
        bq = 2 * np.pi * np.linalg.inv(np.array([a1, a2, a3])).T
        ba = 2 * np.pi * bulk('Si', 'diamond', a=a_A).cell.reciprocal()
        frac_ase = (kl @ bq) @ np.linalg.inv(ba)                               # -> ASE fractional
        N = int(round(self.nk ** (1 / 3)))
        gi = np.round(self.kf * N).astype(int) % N
        lut = np.full(N ** 3, -1, int); lut[gi[:, 0] * N * N + gi[:, 1] * N + gi[:, 2]] = np.arange(self.nk)
        ki = np.round(frac_ase * N).astype(int) % N
        assert np.abs(frac_ase * N - np.round(frac_ase * N)).max() < 1e-6, 'EPW k list is not on the grid'
        gidx = lut[ki[:, 0] * N * N + ki[:, 1] * N + ki[:, 2]]
        assert (gidx >= 0).all()
        rep = self.irr[gidx]                                                   # irreducible representative of each EPW k
        assert len(np.unique(rep)) == len(rep), 'EPW k list does not cover each star once'
        g1 = 2e-3 * c['imsig'] / HBAR_EVS; gT = 2e-3 * h['imsig'] / HBAR_EVS
        mode = c['mode']; hwm = self.hw[mode]; nBm = nB[mode]
        em = (nBm + 1) * g1; ab = np.clip(gT - em, 0, None)
        ik = c['ik'] - 1; ib = c['ibnd'] - 1
        Erel = c['E']                                                          # E - E_F (eV)
        vbm = vbm_rel                                                          # VBM - E_F (run sets E_F = VBM + 0.3)
        nv = 4
        Gem_r = {0: np.zeros((self.nk, self.nb[0], len(self.hw))), 1: np.zeros((self.nk, self.nb[1], len(self.hw)))}
        Gab_r = {0: np.zeros_like(Gem_r[0]), 1: np.zeros_like(Gem_r[1])}
        Ekin_epw = {0: np.full((self.nk, self.nb[0]), np.nan), 1: np.full((self.nk, self.nb[1]), np.nan)}
        cbm_epw = Erel[ib >= nv].min() if (ib >= nv).any() else np.nan
        for kind in (0, 1):
            s = (ib >= nv) if kind == 0 else (ib < nv)
            bb = ib[s] - nv if kind == 0 else ib[s]
            ok = bb < self.nb[kind]
            r, b_, m_ = rep[ik[s][ok]], bb[ok], mode[s][ok]
            np.add.at(Gem_r[kind], (r, b_, m_), em[s][ok]); np.add.at(Gab_r[kind], (r, b_, m_), ab[s][ok])
            Ekin_epw[kind][r, b_] = (Erel[s][ok] - cbm_epw) if kind == 0 else (vbm - Erel[s][ok])
        if self.qp_maps is not None:    # QP bands: same coupling, final-state density at fixed energy / m'(x) of the PBE EPW state
            for kind, key in ((0, 'c'), (1, 'v')):
                x = Ekin_epw[kind]; f = np.where(np.isfinite(x), 1.0 / self.qp_maps[key][1](np.nan_to_num(x)), 1.0)
                Gem_r[kind] *= f[..., None]; Gab_r[kind] *= f[..., None]
                Ekin_epw[kind] = np.where(np.isfinite(x), self.qp_maps[key][0](np.nan_to_num(x)), np.nan)   # for the energy check
        # degenerate groups (GPAW energies at the representative): mean rates
        chk = {}
        for kind in (0, 1):
            reps = np.unique(rep)
            for k in reps:
                e = self.Ekin[kind][k]
                for b in range(self.nb[kind]):
                    mem = np.abs(e - e[b]) < 2e-3
                    if mem.sum() > 1:
                        Gem_r[kind][k, b] = Gem_r[kind][k, mem].mean(0); Gab_r[kind][k, b] = Gab_r[kind][k, mem].mean(0)
            self.Gem[kind] = Gem_r[kind][self.irr]; self.Gab[kind] = Gab_r[kind][self.irr]
            dE = (Ekin_epw[kind][reps] - self.Ekin[kind][reps]); lo = self.Ekin[kind][reps] < 7.0
            chk[kind] = dict(n=int(np.isfinite(dE[lo]).sum()), median_abs_dE=float(np.nanmedian(np.abs(dE[lo]))),
                             p95_abs_dE=float(np.nanpercentile(np.abs(dE[lo]), 95)), missing=int(np.isnan(dE[lo]).sum()))
        return chk

    # ------------------------------------------------------------------------------------------------------------------------------
    def _pick(self, kind, E, mode=None):
        """Flat state index (k * nb + b) near energy E for each carrier: landing weights of phonon mode `mode` (array, per carrier)
        or uniform (mode None)."""
        Es = self.Es[kind]; n = len(E); out = np.empty(n, int)
        lo = np.searchsorted(Es, E - self.delta); hi = np.searchsorted(Es, E + self.delta)
        empty = hi <= lo
        if empty.any():                                                         # no state in the window: nearest state
            self.stats['window_widened'] += int(empty.sum())
            j = np.clip(np.searchsorted(Es, E[empty]), 1, len(Es) - 1)
            j = np.where(np.abs(Es[j - 1] - E[empty]) < np.abs(Es[j] - E[empty]), j - 1, j)
            lo[empty] = j; hi[empty] = j + 1
        if mode is None:
            c = self.cum_u[kind]
            u = c[lo] + self.rng.random(n) * (c[hi] - c[lo])
            idx = np.clip(np.searchsorted(c, u, 'right') - 1, lo, hi - 1)
        else:
            idx = np.empty(n, int)
            for m in np.unique(mode):
                s = mode == m; c = self.cum[kind][:, m]
                tot = c[hi[s]] - c[lo[s]]
                u = c[lo[s]] + self.rng.random(s.sum()) * tot
                ii = np.clip(np.searchsorted(c, u, 'right') - 1, lo[s], hi[s] - 1)
                zero = tot <= 0                                                 # no weight in the window: uniform
                if zero.any():
                    ii[zero] = lo[s][zero] + (self.rng.random(zero.sum()) * (hi[s][zero] - lo[s][zero])).astype(int)
                idx[s] = ii
        out[:] = self.order[kind][idx]
        return out

    def _split(self, Q, W):
        """e/h split of a created pair of energy W (incl. the gap) and momentum Q (1/A) from S(Q, w, f); JDOS fallback."""
        x = np.maximum(W - self.Eg, 0.0); n = len(W)
        Ee = np.full(n, np.nan)
        iq = np.clip(np.searchsorted(self.Qe, Q) - 1, 0, self.cdf.shape[0] - 1)
        iw = np.searchsorted(self.we, W) - 1
        ok = (iw >= 0) & (iw < self.cdf.shape[1]) & (Q <= self.Qe[-1])
        ok[ok] &= self.Sok[iq[ok], iw[ok]]
        if ok.any():
            c = self.cdf[iq[ok], iw[ok]]                                        # (m, nf)
            u = self.rng.random(ok.sum())
            k = np.minimum((c < u[:, None]).sum(1), len(self.fe) - 2)
            f = self.fe[k] + self.rng.random(ok.sum()) * (self.fe[k + 1] - self.fe[k])
            Ee[ok] = f * x[ok]
        self.n_split += n
        bad = ~ok
        if bad.any():
            self.n_split_fallback += int(bad.sum())
            a, _ = self.mc._split2(x[bad]); Ee[bad] = a
        return Ee, x - Ee

    # ------------------------------------------------------------------------------------------------------------------------------
    def _rates_fb(self, kind, E, st):
        k, b = st // self.nb[kind], st % self.nb[kind]
        Es = self.Ekin[kind][k, b]
        cm = np.interp(E, self.Egrid, self.common[kind])
        if self.ii_mode == 'cascade':                                          # limit test: the central cascade's own rate
            gi = np.interp(E, self.mc._grid, self.mc._rate_ee[kind])
        elif self.ii_mode == 'shell':
            gi = np.interp(E, self.Egrid, self.Rmean[kind]) * cm
        else:
            corr = np.interp(E, self.Egrid, self.Rmean[kind]) / np.maximum(np.interp(Es, self.Egrid, self.Rmean[kind]), 1e-300)
            gi = self.Rii[kind][k, b] * np.where(np.isfinite(corr), corr, 1.0) * cm
        gi = np.where(E >= self.Eth, gi, 0.0)
        if self.ph_mode == 'shell':                                             # the energy-only tables (one quantum per event)
            mc = self.mc
            hwk = np.interp(E, mc._grid, mc._hw_walk[kind]) if kind in mc._hw_walk else np.full(len(E), mc.hw)
            ge = np.where(E >= hwk, np.interp(E, mc._grid, mc._rate_em[kind]), 0.0)
            ga = np.interp(E, mc._grid, mc._rate_ab[kind]) if kind in mc._rate_ab else np.zeros(len(E))
            return gi, ge[:, None], ga[:, None], hwk[:, None]
        ge = self.Gem[kind][k, b]; ga = self.Gab[kind][k, b]
        ge = np.where(E[:, None] >= self.hw[None, :], ge, 0.0)
        return gi, ge, ga, np.broadcast_to(self.hw, ge.shape)

    def _ii_fb(self, kind, E, st):
        """Exact final state of an ii event of carriers in states st: (primary state, primary energy, pair Q, pair W)."""
        k, b = st // self.nb[kind], st % self.nb[kind]
        grp = self.row[kind][k, b]                                              # (n, 6)
        nmem = (grp >= 0).sum(1)
        pickm = (self.rng.random(len(st)) * np.maximum(nmem, 1)).astype(int)
        row = grp[np.arange(len(st)), pickm]
        dsel = self.rng.integers(0, self.draw['j'].shape[1], len(st))
        jrep = self.draw['j'][row, dsel]; b2 = self.draw['b'][row, dsel].astype(int)
        Q = self.draw['Q'][row, dsel].astype(float); w = self.draw['w'][row, dsel].astype(float)
        k2 = self.perm[self.op[k], jrep]                                        # final k rotated into the frame of k
        E2s = self.Ekin[kind][k2, b2]
        E2 = np.clip(E2s + (E - self.Ekin[kind][k, b]), 0.0, None)               # the primary keeps the carrier's small offset
        E2 = np.minimum(E2, E - self.Eg)                                         # the pair needs at least the gap
        return k2 * self.nb[kind] + b2, E2, Q, E - E2

    # ------------------------------------------------------------------------------------------------------------------------------
    def pairs(self, E, n_events, inject=None):
        mc = self.mc
        if inject is not None:
            n = np.zeros(n_events, int); ev = np.arange(n_events); en = np.full(n_events, float(E)); kd = np.full(n_events, int(inject))
        else:
            if E < self.Eg:
                return np.zeros(n_events, int)
            Ex = np.full(n_events, E - self.Eg)
            Ee, Eh = mc.first_pair(Ex) if mc.first_pair is not None else mc._split2(Ex)
            n = np.ones(n_events, int)
            ev = np.concatenate([np.arange(n_events)] * 2)
            en = np.concatenate([Ee, Eh]); kd = np.concatenate([np.zeros(n_events, int), np.ones(n_events, int)])
        st = np.full(len(en), -1, int)
        bo = np.ones(len(en))                                                    # first-event boost (CascadeELF band_first)
        from dmtargets.first_pair import OpticalSplit
        if self.first_k and inject is None and isinstance(mc.first_pair, OpticalSplit):
            sig = mc.first_pair.width
            x = self.Eg + self.tr_Ee + self.tr_Eh - E
            wt = self.tr_w * np.exp(-0.5 * (x / sig) ** 2)
            if wt.sum() > 0:
                pick = self.rng.choice(len(wt), n_events, p=wt / wt.sum())
                ee, eh = self.tr_Ee[pick], self.tr_Eh[pick]
                sc = (E - self.Eg) / np.maximum(ee + eh, 1e-9)                    # exact energy conservation
                en = np.concatenate([ee * sc, eh * sc])
                st = np.concatenate([self.tr_k[pick] * self.nb[0] + self.tr_c[pick], self.tr_k[pick] * self.nb[1] + self.tr_v[pick]])
                st = np.where(en < self.E_fb, st, -1)
                self.stats['first_k'] += n_events
            else:
                self.stats['first_k_fallback'] += n_events
        elif inject is None and getattr(mc, 'band_first', False):
            for kind in (0, 1):
                Ef_, Rf_ = mc.band.first_ratio(kind); s = kd == kind
                if len(Ef_):
                    bo[s] = np.interp(en[s], Ef_, Rf_)
        for it in range(10_000_000):
            act = en >= self.Eth
            ev, en, kd, st, bo = ev[act], en[act], kd[act], st[act], bo[act]
            if not len(en):
                break
            # carriers entering the full-band region without a state get one (uniform among states at their energy)
            need = (en < self.E_fb) & (st < 0)
            for kind in (0, 1):
                s = need & (kd == kind)
                if s.any():
                    st[s] = self._pick(kind, en[s], None)
            new_ev, new_en, new_kd, new_st = [], [], [], []
            for kind in (0, 1):
                # ---- full-band region
                s = np.nonzero((kd == kind) & (en < self.E_fb))[0]
                if len(s):
                    gi, ge, ga, hw = self._rates_fb(kind, en[s], st[s])
                    gi = gi * bo[s]; bo[s] = 1.0
                    tot = gi + ge.sum(1) + ga.sum(1)
                    u = self.rng.random(len(s)) * np.where(tot > 0, tot, 1.0)
                    dead = tot <= 0
                    is_i = (u < gi) & ~dead
                    cem = gi[:, None] + np.cumsum(ge, 1); cab = cem[:, -1:] + np.cumsum(ga, 1)
                    m_em = (u[:, None] < cem).argmax(1); m_ab = (u[:, None] < cab).argmax(1)
                    is_e = ~is_i & ~dead & (u < cem[:, -1])
                    is_a = ~is_i & ~dead & ~is_e
                    en[s[dead]] = 0.0
                    # phonon events: energy -+ hw of the chosen mode, then land
                    for flag, mm, sign in ((is_e, m_em, -1.0), (is_a, m_ab, +1.0)):
                        if flag.any():
                            idx = s[flag]; mode = mm[flag]
                            en[idx] = en[idx] + sign * hw[flag, mode]
                            self.stats['ph_fb'] += int(flag.sum())
                            alive = (en[idx] >= self.Eth) & (en[idx] < self.E_fb)
                            if alive.any():
                                st[idx[alive]] = (self._pick(kind, en[idx[alive]], mode[alive] if self.ph_mode == 'state' else None)
                                                  if self.landing == 'micro' and self.ph_mode == 'state'
                                                  else self._pick(kind, en[idx[alive]], None))
                            st[idx[~alive]] = -1
                    if is_i.any():
                        idx = s[is_i]; self.stats['ii_fb'] += len(idx)
                        np.add.at(n, ev[idx], 1)
                        if self.final == 'cascade':
                            w, Ee2, Eh2 = mc._band_collision(en[idx], np.full(len(idx), kind))
                            en[idx] = en[idx] - w; st[idx] = -1
                        else:
                            st2, E2, Q, W = self._ii_fb(kind, en[idx], st[idx])
                            Ee2, Eh2 = self._split(Q, W)
                            en[idx] = E2; st[idx] = st2
                        new_ev += [ev[idx], ev[idx]]; new_en += [Ee2, Eh2]
                        new_kd += [np.zeros(len(idx), int), np.ones(len(idx), int)]; new_st += [np.full(2 * len(idx), -1)]
                # ---- energy-only region (central cascade, one event per iteration)
                s = np.nonzero((kd == kind) & (en >= self.E_fb))[0]
                if len(s):
                    e = en[s]
                    gi = np.interp(e, mc._grid, mc._rate_ee[kind]) * bo[s]; bo[s] = 1.0
                    hwk = np.interp(e, mc._grid, mc._hw_walk[kind]) if kind in mc._hw_walk else np.full(len(e), mc.hw)
                    ge = np.interp(e, mc._grid, mc._rate_em[kind])
                    ga = np.interp(e, mc._grid, mc._rate_ab[kind]) if kind in mc._rate_ab else mc.n_ph * np.interp(e + mc.hw, mc._grid, mc._rate_em[kind])
                    tot = gi + ge + ga
                    u = self.rng.random(len(s)) * tot
                    is_i = u < gi; is_e = ~is_i & (u < gi + ge); is_a = ~is_i & ~is_e
                    en[s[is_e]] -= hwk[is_e]; en[s[is_a]] += hwk[is_a]
                    self.stats['ph_hi'] += int((is_e | is_a).sum())
                    if is_i.any():
                        idx = s[is_i]; self.stats['ii_hi'] += len(idx)
                        np.add.at(n, ev[idx], 1)
                        w, Ee2, Eh2 = mc._band_collision(en[idx], np.full(len(idx), kind))
                        en[idx] = en[idx] - w
                        new_ev += [ev[idx], ev[idx]]; new_en += [Ee2, Eh2]
                        new_kd += [np.zeros(len(idx), int), np.ones(len(idx), int)]; new_st += [np.full(2 * len(idx), -1)]
                    st[s] = -1                                                   # (re)assigned on entering the full-band region
            if new_en:
                ev = np.concatenate([ev] + new_ev); en = np.concatenate([en] + new_en)
                kd = np.concatenate([kd] + new_kd); st = np.concatenate([st] + new_st)
                bo = np.concatenate([bo, np.ones(len(en) - len(bo))])
        return n
