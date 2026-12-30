"""CascadeExt: CascadeELF with the physics of completeness items M4 / M5 / M5b (docs/theory/dm_bulk_physics_2026-12-17.md sec. 8k, 8l).

Switches (ext = iterable of names; none = identical physics to CascadeELF, discrete-phonon branch):
  'sqwf'   e/h energy sharing of a loss-function (energy-only regime) ionizing collision from the momentum-resolved pair spectrum
           S(Q, w, f) (src/analysis/dm_pair_split.py table) instead of the joint DOS: Q is drawn from the collision's own kinematic
           weight ELF(Q, w) / Q on [q-, q+], then f (electron share of w - E_g) from S at (Q, w). Outside the table (w > 25 eV,
           Q > 8 1/A or no weight) the joint-DOS split is kept and counted (self.stats).
  'valext' valence losses above the loss package's w_max (60.4 eV): the hard-collision / Bethe-ridge part of the valence loss
           function for primaries above E_hi, ELF(q, w) = (w'/w) L0(w'), w' = w - q^2/2 (Ashley, J. Electron Spectrosc. 46, 199
           (1988)); L0 = the package optical ELF below 50 eV, the Chantler atomic valence f2 above 60.4 eV (linear splice between).
  'hi'     the high-energy stage alone (carriers above E_hi collide with the PACKAGE valence loss function at their true energy,
           no phonons) -- the reference for isolating 'valext' and 'core' (both imply it).
  'core'   Si core shells L2,3 (99.4 eV), L1 (149.7 eV), K (1839 eV) with the same Ashley dispersion of the Chantler (Dirac-Hartree-
           Fock atomic) core f2, and the core-hole relaxation: L2,3 -> L2,3VV Auger (fluorescence 3.8e-4: L-M1 photon reabsorbed);
           L1 -> Coster-Kronig L1L2,3V (0.96) else L1VV; K -> fluorescence (0.0429; K-L2,3 / K-M2,3 photons reabsorbed in the bulk:
           escape is a detector-geometry effect) else KLL Auger (KL1L1 / KL1L2,3 / KL2,3L2,3 = 0.08 / 0.27 / 0.65, light-element
           ratio, approximate). Two-hole Auger final states share energy with weight g_v(e1) g_v(e2) (energy-only).
Energy bookkeeping: a hole at level X costs B_X (core: absorption edge; valence at depth e below the VBM: E_g + e); an Auger X -> Y Z
electron has kinetic energy B_X - B_Y - B_Z above the CBM. Every electron put into the conduction band is one counted pair.
Above E_hi (default 60 eV) carriers only collide (phonon loss per collision < 10 meV there); at or below E_hi the CascadeELF discrete
walk runs unchanged (with 'sqwf' in its collisions).
Extra entry points: pairs_photon(E_ph, n) (photoabsorption: valence / L2,3 / L1 / K by their f2 shares at E_ph) and
pairs_core_step(shell, n) (a core hole plus a conduction electron at rest: the Compton-step deposits of Botti et al. 2022).
"""
import json
import numpy as np

from dmtargets.ionization import CascadeELF, ee_kernel, HA_EV, BOHR_A

R_E_A = 2.8179403262e-5            # classical electron radius (Angstrom)
HC_EV_A = 12398.419843
KLL = (('L1', 'L1', 0.08), ('L1', 'L23', 0.27), ('L23', 'L23', 0.65))


class CascadeExt(CascadeELF):
    def __init__(self, mrp, *args, ext=(), xray_json=None, split_npz=None, E_hi=60.0, Emax=12000.0, **kw):
        super().__init__(mrp, *args, **kw)
        assert self.discrete, 'CascadeExt extends the discrete-phonon branch only'
        self.ext = set(ext); self.E_hi = float(E_hi); self.Emax = float(Emax)
        self.stats = dict(sqwf_used=0, sqwf_fallback=0, hi_valence=0, hi_core=dict(L23=0, L1=0, K=0), photon_shell={})
        self._mrp = mrp
        rho = args[8] if len(args) > 8 else kw.get('rho_g_cm3', 2.329)
        self.n_at = rho / 28.0855 * 6.02214076e23 * 1e-24                      # atoms / A^3
        if 'sqwf' in self.ext:
            self._init_sqwf(split_npz)
        if self.ext & {'valext', 'core', 'hi'}:
            self._init_hi(xray_json)

    # ------------------------------------------------------------------ S(Q, w, f) sharing
    def _init_sqwf(self, split_npz):
        d = np.load(split_npz, allow_pickle=True)
        S = d['S']; self.sq_Qe = d['Q_edges']; self.sq_we = d['w_edges']; self.sq_fe = d['f_edges']
        Sw = S.sum(2, keepdims=True)
        self.sq_cdf = np.cumsum(S, 2) / np.where(Sw > 0, Sw, 1.0); self.sq_ok = Sw[..., 0] > 0
        Qc = 0.5 * (self.sq_Qe[1:] + self.sq_Qe[:-1]); wc = 0.5 * (self.sq_we[1:] + self.sq_we[:-1])
        q = np.asarray(self._mrp.q_invA, float); w = np.asarray(self._mrp.omega_eV, float); L = np.nan_to_num(np.asarray(self._mrp.elf, float))
        Lq = np.array([np.interp(np.log(Qc), np.log(q), L[:, j]) for j in range(len(w))]).T          # [Qc, w_pkg]
        self.sq_L = np.array([np.interp(wc, w, Lq[i]) for i in range(len(Qc))])                     # [Qc, wc]
        self.sq_Qc = Qc

    def _sqwf_split(self, en, kd, w):
        """(Ee, Eh) for collisions of carriers (en, kd) losing w; NaN where the table does not apply."""
        x = np.maximum(w - self.Eg, 0.0)
        Ee = np.full(len(w), np.nan); Eh = np.full(len(w), np.nan)
        iw = np.searchsorted(self.sq_we, w) - 1
        for t in range(len(w)):
            if iw[t] < 0 or iw[t] >= self.sq_cdf.shape[1] or x[t] <= 0:
                continue
            m = np.interp(en[t], self._grid, self.mass[int(kd[t])]) if en[t] <= self._grid[-1] else 1.0
            Ea, wa = en[t] / HA_EV, w[t] / HA_EV
            if wa > Ea:
                continue
            qp = (np.sqrt(2 * m * Ea) + np.sqrt(2 * m * (Ea - wa))) / BOHR_A; qm = (np.sqrt(2 * m * Ea) - np.sqrt(2 * m * (Ea - wa))) / BOHR_A
            sel = (self.sq_Qc >= qm) & (self.sq_Qc <= qp) & self.sq_ok[:, iw[t]]
            if not sel.any():
                continue
            p = np.where(sel, self.sq_L[:, iw[t]] / self.sq_Qc, 0.0)
            if p.sum() <= 0:
                continue
            iq = self.rng.choice(len(p), p=p / p.sum())
            k = min(int(np.searchsorted(self.sq_cdf[iq, iw[t]], self.rng.random())), len(self.sq_fe) - 2)
            f = self.sq_fe[k] + self.rng.random() * (self.sq_fe[k + 1] - self.sq_fe[k])
            Ee[t], Eh[t] = f * x[t], (1 - f) * x[t]
        return Ee, Eh

    def _split_collision(self, en, kd, w):
        if 'sqwf' in self.ext:
            Ee, Eh = self._sqwf_split(en, kd, w)
            bad = np.isnan(Ee)
            self.stats['sqwf_used'] += int((~bad).sum()); self.stats['sqwf_fallback'] += int(bad.sum())
            if bad.any():
                a, b = self._split2(np.maximum(w[bad] - self.Eg, 0.0)); Ee[bad], Eh[bad] = a, b
            return Ee, Eh
        return self._split2(np.maximum(w - self.Eg, 0.0))

    def _band_collision(self, en, kd):
        """As CascadeELF._band_collision; the loss-function-regime split goes through _split_collision."""
        w = self._loss(en, kd)
        qb = np.full(len(en), -1)
        if self.band_secondary:
            for kind in (0, 1):
                s = kd == kind
                if s.any():
                    wb, qbb = self.band.sample_loss(en[s], kind, self.band_variant, self.rng)
                    ok = np.isfinite(wb)
                    ww = w[s]; ww[ok] = np.clip(wb[ok], 0.0, en[s][ok]); w[s] = ww
                    qq = qb[s]; qq[ok] = qbb[ok]; qb[s] = qq
        Ee, Eh = self._split_collision(en, kd, w)
        if self.band_secondary:
            be, bh = self.band.sample_split(np.maximum(w, self.Eg), qb, self.rng)
            ok = np.isfinite(be)
            Ee = np.where(ok, be, Ee); Eh = np.where(ok, bh, Eh)
        return w, Ee, Eh

    # ------------------------------------------------------------------ high-energy stage: valence Bethe ridge + core shells
    def _init_hi(self, xray_json):
        X = json.load(open(xray_json))
        Ef = np.array(X['E_eV']); f2 = np.array(X['f2']); lev = X['levels']
        self.B = dict(L23=(2 * lev['L3']['edge_eV'] + lev['L2']['edge_eV']) / 3, L1=lev['L1']['edge_eV'], K=lev['K']['edge_eV'])
        self.wK = lev['K']['fluor_yield']; self.wL23 = 0.5 * (lev['L2']['fluor_yield'] + lev['L3']['fluor_yield'])
        ck = sum(c['prob'] for c in X['coster_kronig'] if c['initial'] == 'L1' and c['final'] in ('L2', 'L3'))
        self.ck_L1 = ck
        lines = [l for l in X['lines'] if l['initial'] == 'K']
        tot = sum(l['intensity'] for l in lines)
        self.K_lines = [(l['final'], l['E_eV'], l['intensity'] / tot) for l in lines]
        fL1 = 1 - 1 / lev['L1']['jump']; fK = 1 - 1 / lev['K']['jump']
        # valence f2: data below the L2,3 edge, omega^-1.5 tail above (the asymptotic form of an s/p valence f2)
        e0 = 98.5; f0 = np.interp(e0, Ef, f2)
        f2v = np.where(Ef < e0, f2, f0 * (e0 / Ef) ** 1.5)
        f2c = np.where(Ef >= self.B['L23'] - 0.3, np.clip(f2 - f2v, 0, None), 0.0)
        share = {'K': np.where(Ef >= self.B['K'], fK, 0.0)}
        share['L1'] = np.where(Ef >= self.B['L1'], fL1 * (1 - share['K']), 0.0)
        share['L23'] = 1 - share['K'] - share['L1']
        eps2 = lambda e, f: self.n_at * R_E_A * (HC_EV_A / e) ** 2 * f / np.pi      # eps2 = n r_e lambda^2 f2 / pi; ELF ~ eps2 here
        self._f2 = dict(E=Ef, val=f2v, core={s: f2c * share[s] for s in ('L23', 'L1', 'K')}, tot=f2)
        # optical valence ELF L0(w): package (q -> 0) below 50 eV, atomic f2 above 60.4 eV, linear splice in between
        wp = np.asarray(self._mrp.omega_eV, float); Lp = np.nan_to_num(np.asarray(self._mrp.elf, float))[0]
        self.splice = dict(pkg_at_60=float(np.interp(60.0, wp, Lp)), f2_at_60=float(eps2(60.0, np.interp(60.0, Ef, f2v))))
        def L0_val(w):
            a = np.interp(w, wp, Lp, right=0.0); b = eps2(np.maximum(w, 1e-3), np.interp(w, Ef, f2v))
            t = np.clip((w - 50.0) / (wp[-1] - 50.0), 0, 1)
            return np.where(w <= 50.0, a, (1 - t) * a + t * b)
        L0 = {'val': L0_val}
        for s in ('L23', 'L1', 'K'):
            L0[s] = (lambda w, s=s: np.where(w >= self.B[s], eps2(np.maximum(w, 1e-3), np.interp(w, Ef, self._f2['core'][s])), 0.0))
        # kernels K_c(E, w) = int dq/q (w'/w) L0_c(w'), w' = w - q^2/2 (a.u.), on log grids, primary mass 1 (E > E_hi)
        self.hE = np.geomspace(self.E_hi, self.Emax, 140)
        self.hw = np.unique(np.concatenate([np.geomspace(self.Eg, self.Emax, 700)] + [np.linspace(b, b + 30, 61) for b in self.B.values()]))
        qa = np.geomspace(1e-3, 60.0, 900)                                        # 1/bohr
        lq = np.log(qa)
        Ea = self.hE / HA_EV
        self.hK = {}
        for c in ('val',) + (('L23', 'L1', 'K') if 'core' in self.ext else ()):
            Kc = np.zeros((len(Ea), len(self.hw)))
            for j, wv in enumerate(self.hw):
                if c == 'val' and ('valext' not in self.ext or wv <= wp[-1]):
                    continue
                wpr = wv - 0.5 * qa ** 2 * HA_EV                                      # w' (eV)
                f = np.where(wpr > 0, (wpr / wv) * L0[c](np.maximum(wpr, 0.0)), 0.0)
                F = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(lq))])
                wa = wv / HA_EV; ok = Ea > wa
                if not ok.any():
                    continue
                qp = np.sqrt(2 * Ea[ok]) + np.sqrt(2 * (Ea[ok] - wa)); qm = np.sqrt(2 * Ea[ok]) - np.sqrt(2 * (Ea[ok] - wa))
                Kc[ok, j] = np.clip(np.interp(np.log(qp), lq, F) - np.interp(np.log(np.maximum(qm, qa[0])), lq, F), 0, None)
            self.hK[c] = Kc
        # the package part of the valence channel (w <= 60.4 eV) on the same E grid
        Kp, wpk = ee_kernel(self._mrp, self.hE, self.Eg)
        Kv = self.hK['val'] + np.array([np.interp(self.hw, wpk, Kp[i], right=0.0) for i in range(len(self.hE))])
        self.hK['val'] = Kv
        dw = np.gradient(self.hw)
        self.h_lam = {c: (K * dw[None, :]).sum(1) / (np.pi * Ea) for c, K in self.hK.items()}       # 1/bohr
        self.h_cdf = {c: np.cumsum(K * dw[None, :], 1) / np.maximum(np.cumsum(K * dw[None, :], 1)[:, -1:], 1e-300) for c, K in self.hK.items()}

    def _hi_collide(self, en):
        """Channel and loss w for collisions of electrons with energies en > E_hi."""
        i = np.clip(np.searchsorted(self.hE, en), 0, len(self.hE) - 1)
        chans = list(self.hK)
        lam = np.array([self.h_lam[c][i] for c in chans]).T                        # (n, nchan)
        u = self.rng.random(len(en)) * lam.sum(1)
        ci = (u[:, None] > np.cumsum(lam, 1)).sum(1)
        w = np.empty(len(en))
        for k, c in enumerate(chans):
            s = ci == k
            if s.any():
                uu = self.rng.random(s.sum())
                j = np.array([np.searchsorted(self.h_cdf[c][ii], x) for ii, x in zip(i[s], uu)])
                w[s] = self.hw[np.clip(j, 0, len(self.hw) - 1)]
        return np.array(chans)[ci], np.minimum(w, en)

    def _two_holes(self, avail):
        """Two valence-hole depths (e1, e2) with weight g_v(e1) g_v(e2), e1 + e2 <= avail (SIR over 64 candidates)."""
        top = min(avail, float(self.Ev[self.gv > 1e-8].max()))
        u = self.rng.random((64, 2)) * top
        wt = self.g(1, u[:, 0]) * self.g(1, u[:, 1]) * (u.sum(1) <= avail)
        if wt.sum() <= 0:
            return 0.0, 0.0
        k = self.rng.choice(64, p=wt / wt.sum())
        return float(u[k, 0]), float(u[k, 1])

    def _one_hole(self, avail):
        top = min(avail, float(self.Ev[self.gv > 1e-8].max()))
        u = self.rng.random(64) * top; wt = self.g(1, u)
        return float(u[self.rng.choice(64, p=wt / wt.sum())]) if wt.sum() > 0 else 0.0

    def _relax(self, shell):
        """Core hole relaxation: (list of (kind, energy) carriers, pairs added)."""
        out, dn = [], 0
        if shell == 'L23':
            if self.rng.random() < self.wL23:                                         # L-M1 photon, reabsorbed by the valence
                e = self._one_hole(self.B['L23'] - self.Eg); out.append((1, e))
                c, d = self._photoabsorb(self.B['L23'] - self.Eg - e, valence_only=True); return out + c, dn + d
            e1, e2 = self._two_holes(self.B['L23'] - 2 * self.Eg)
            out += [(1, e1), (1, e2), (0, self.B['L23'] - 2 * self.Eg - e1 - e2)]; dn += 1
        elif shell == 'L1':
            if self.rng.random() < self.ck_L1:                                        # Coster-Kronig L1 -> L2,3 V
                e = self._one_hole(self.B['L1'] - self.B['L23'] - self.Eg)
                out += [(1, e), (0, self.B['L1'] - self.B['L23'] - self.Eg - e)]; dn += 1
                c, d = self._relax('L23'); out += c; dn += d
            else:
                e1, e2 = self._two_holes(self.B['L1'] - 2 * self.Eg)
                out += [(1, e1), (1, e2), (0, self.B['L1'] - 2 * self.Eg - e1 - e2)]; dn += 1
        elif shell == 'K':
            if self.rng.random() < self.wK:
                r = self.rng.random(); acc = 0.0
                for fin, Eline, p in self.K_lines:
                    acc += p
                    if r <= acc:
                        break
                if fin in ('L2', 'L3', 'L1'):
                    c, d = self._relax('L1' if fin == 'L1' else 'L23'); out += c; dn += d
                    Eph = self.B['K'] - self.B['L1' if fin == 'L1' else 'L23']
                else:                                                                 # K-M2,3: valence hole
                    e = self._one_hole(5.0); out.append((1, e)); Eph = self.B['K'] - self.Eg - e
                c, d = self._photoabsorb(Eph); out += c; dn += d
            else:
                r = self.rng.random(); acc = 0.0
                for a, b, p in KLL:
                    acc += p
                    if r <= acc:
                        break
                out.append((0, self.B['K'] - self.B[a] - self.B[b])); dn += 1
                for s in (a, b):
                    c, d = self._relax(s); out += c; dn += d
        return out, dn

    def _photoabsorb(self, Eph, valence_only=False):
        """Photon of energy Eph absorbed in the bulk: (carriers, pairs added)."""
        F = self._f2
        p = {'val': float(np.interp(Eph, F['E'], F['val']))}
        if not valence_only and 'core' in self.ext:
            for s in ('L23', 'L1', 'K'):
                p[s] = float(np.interp(Eph, F['E'], F['core'][s])) if Eph >= self.B[s] else 0.0
        ks = list(p); pr = np.array([p[k] for k in ks]); pr = pr / pr.sum()
        ch = ks[self.rng.choice(len(ks), p=pr)]
        self.stats['photon_shell'][ch] = self.stats['photon_shell'].get(ch, 0) + 1
        if ch == 'val':
            Ee, Eh = self._split2(np.array([max(Eph - self.Eg, 0.0)]))
            return [(0, float(Ee[0])), (1, float(Eh[0]))], 1
        out, dn = [(0, Eph - self.B[ch])], 1
        c, d = self._relax(ch)
        return out + c, dn + d

    def _hi_stage(self, n, ev, en, kd):
        """Run all carriers above E_hi (electrons) down to E_hi; returns the population at or below E_hi."""
        keep_ev, keep_en, keep_kd = [ev], [en], [kd]
        lo = en <= self.E_hi
        keep_ev[0], keep_en[0], keep_kd[0] = ev[lo], en[lo], kd[lo]
        hev, hen, hkd = ev[~lo], en[~lo], kd[~lo]
        while len(hen):
            ch, w = self._hi_collide(hen)
            new_ev, new_en, new_kd = [hev], [hen - w], [hkd]
            val = ch == 'val'
            if val.any():
                self.stats['hi_valence'] += int(val.sum())
                Ee, Eh = self._split_collision(hen[val], hkd[val], w[val])
                np.add.at(n, hev[val], 1)
                new_ev += [hev[val], hev[val]]; new_en += [Ee, Eh]; new_kd += [np.zeros(val.sum(), int), np.ones(val.sum(), int)]
            for t in np.nonzero(~val)[0]:
                s = str(ch[t]); self.stats['hi_core'][s] += 1
                n[hev[t]] += 1
                car, dn = self._relax(s); n[hev[t]] += dn
                car = [(0, w[t] - self.B[s])] + car
                new_ev.append(np.full(len(car), hev[t])); new_en.append(np.array([c[1] for c in car], float))
                new_kd.append(np.array([c[0] for c in car], int))
            ev2, en2, kd2 = np.concatenate(new_ev), np.concatenate(new_en), np.concatenate(new_kd)
            ok = en2 > 0
            ev2, en2, kd2 = ev2[ok], en2[ok], kd2[ok]
            lo = en2 <= self.E_hi
            keep_ev.append(ev2[lo]); keep_en.append(en2[lo]); keep_kd.append(kd2[lo])
            hev, hen, hkd = ev2[~lo], en2[~lo], kd2[~lo]
        return np.concatenate(keep_ev), np.concatenate(keep_en), np.concatenate(keep_kd)

    # ------------------------------------------------------------------ cascades
    def _run(self, n, ev, en, kd, boost):
        """The CascadeELF discrete-phonon loop from a given population (boost: first-event factors or None)."""
        if self.ext & {'valext', 'core', 'hi'}:
            hi = en > self.E_hi
            if hi.any():
                if boost is not None:
                    keep = ~hi; boost_lo = boost[keep]
                ev_l, en_l, kd_l = ev[~hi], en[~hi], kd[~hi]
                ev_h, en_h, kd_h = self._hi_stage(n, ev[hi], en[hi], kd[hi])
                ev = np.concatenate([ev_l, ev_h]); en = np.concatenate([en_l, en_h]); kd = np.concatenate([kd_l, kd_h])
                if boost is not None:
                    boost = np.concatenate([boost_lo, np.ones(len(ev_h))])
        first = True
        while len(en):
            act = en >= max(self.Eg, self.Eth)
            ev, en, kd = ev[act], en[act], kd[act]
            if boost is not None and first:
                boost = boost[act]
            if not len(en):
                break
            new, ok = self._phonon_walk(en, kd, boost=boost if first else None)
            first = False
            ev, en, kd = ev[ok], new[ok], kd[ok]
            if not len(en):
                break
            w, Ee2, Eh2 = self._band_collision(en, kd)
            np.add.at(n, ev, 1)
            ev = np.concatenate([ev, ev, ev]); kd = np.concatenate([kd, np.zeros(len(w), int), np.ones(len(w), int)])
            en = np.concatenate([en - w, Ee2, Eh2])
        return n

    def pairs(self, E, n_events, inject=None):
        if inject is not None:
            n = np.zeros(n_events, int)
            ev = np.arange(n_events); en = np.full(n_events, float(E)); kd = np.full(n_events, int(inject))
        else:
            if E < self.Eg:
                return np.zeros(n_events, int)
            Ex = np.full(n_events, E - self.Eg)
            Ee, Eh = self.first_pair(Ex) if self.first_pair is not None else self._split2(Ex)
            n = np.ones(n_events, int)
            ev = np.concatenate([np.arange(n_events)] * 2)
            en = np.concatenate([Ee, Eh]); kd = np.concatenate([np.zeros(n_events, int), np.ones(n_events, int)])
            if self.first_escape is not None:
                pe, Ebe, Ebh = self.first_escape
                lost = ((kd == 0) & (en > Ebe) | (kd == 1) & (en > Ebh)) & (self.rng.random(len(en)) < pe)
                en = np.where(lost, 0.0, en)
        boost = None
        if self.band_first and inject is None:
            boost = np.ones(len(en))
            for kind in (0, 1):
                Ef_, Rf_ = self.band.first_ratio(kind)
                s = kd == kind
                if len(Ef_):
                    boost[s] = np.interp(en[s], Ef_, Rf_)
        return self._run(n, ev, en, kd, boost)

    def _from_carriers(self, n_events, gen):
        """Events built by gen() -> (carriers, pairs); then the cascade."""
        n = np.zeros(n_events, int); evs, ens, kds = [], [], []
        for i in range(n_events):
            car, dn = gen(); n[i] += dn
            evs.append(np.full(len(car), i)); ens.append(np.array([c[1] for c in car], float)); kds.append(np.array([c[0] for c in car], int))
        ev, en, kd = np.concatenate(evs), np.concatenate(ens), np.concatenate(kds)
        ok = en > 0
        return self._run(n, ev[ok], en[ok], kd[ok], None)

    def pairs_photon(self, Eph, n_events):
        """Pairs per absorbed photon of energy Eph (bulk; all secondary photons reabsorbed)."""
        assert 'core' in self.ext or Eph < 99.0, "pairs_photon above the L edge needs ext 'core'"
        return self._from_carriers(n_events, lambda: self._photoabsorb(float(Eph)))

    def pairs_core_step(self, shell, n_events, Ekin=0.0):
        """Pairs per core ionization of `shell` with the ejected electron at kinetic energy Ekin above the CBM (Compton step)."""
        def gen():
            car, dn = self._relax(shell)
            return [(0, float(Ekin))] + car, dn + 1
        return self._from_carriers(n_events, gen)
