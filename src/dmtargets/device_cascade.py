"""Depth-resolved photo-yield model of a silicon device surface, built on the bulk cascade (dmtargets.ionization.CascadeELF): same
ionization and phonon rates, same pair creation (band tables), same photon first-pair split; adds where the carriers are.

Why: UV photons (3-8 eV) are absorbed within d ~ 5-30 nm of the surface, comparable to the hot-carrier mean free path (~10 nm), so a
measured photo-yield is a device property. Physics added (each switchable, with its own parameter and uncertainty):
  * absorption depth z ~ Exp(d(hw)) (measured n, k; data/si_ionization/si_absorption_length.json) and the monochromator bandpass;
  * ballistic flights between events at the band group velocity v(E) (Wannier, <n|dH/dk|n>), directions randomised by every
    phonon / ionization event (isotropic), z the depth below the Si/SiO2 interface;
  * the interface (z = 0): a carrier hitting it with kinetic energy E and direction cosine mu is emitted into the oxide when the
    perpendicular energy in the oxide E - Phi - E (1 - mu^2) m_Si / m_ox > 0 (parallel momentum conserved), with the quantum step
    transmission T = 4 (k1/m1)(k2/m2) / (k1/m1 + k2/m2)^2; otherwise reflected (specular or diffuse). Barriers: electrons
    Phi_e = 3.1-3.25 eV (Williams, Phys. Rev. 140, A569 (1965); Goodman 1966), holes Phi_h = 4.4-4.7 eV (Si/SiO2 valence band offset,
    e.g. Keister et al., JVST B 17, 1831 (1999)); image-force lowering dPhi. A fraction f_bs of emitted carriers backscatter into Si
    (oxide phonon scattering) having lost E_bs; an emitted electron that does not backscatter returns as a thermal electron with
    probability f_ret (it is counted but makes no more pairs);
  * free-carrier (majority hole gas) energy loss in the doped surface layer N(z) = N_s exp(-z / L): Lindhard RPA loss function of a
    degenerate hole gas (mass m_h) in a background eps_inf (the same Ritchie rate formula as the impact-ionization rate);
  * electrons that thermalise within D_x of the surface are lost (Lewis et al.'s effective extraction depth).
Counting follows Lewis et al. (EPJC 2025, arXiv:2410.13033): their p_n is the distribution of the number of ELECTRONS reaching the
avalanche region, normalised to photons giving at least one, p_n = q_n / (1 - q_0).
With surface=False and N_s = 0 the model is the bulk cascade (checked in src/tests/test_device_cascade.py).
"""
from __future__ import annotations

import json, os
import numpy as np

HA_EV = 27.211386245988
BOHR_NM = 0.0529177210903
AU_V_MS = 2.18769126364e6                     # atomic unit of velocity (m/s)
AU_T_S = 2.4188843265857e-17
HC_EVNM = 1239.84198


def group_velocity_table(wdir, nk=60000, seed=3, emax=12.0, de=0.1):
    """Shell-averaged band speed |v|(E) (m/s) per carrier kind from the Wannier model (diagonal of dH/dk, exact band velocities).
    Electrons: conduction bands 4-17 from the CBM; holes: valence bands 0-3 from the VBM. Returns dict(E, v_e, v_h, n_e, n_h)."""
    from dmtargets.ii_band import wannier_model, tb_bands
    m = wannier_model(wdir)
    rng = np.random.default_rng(seed)
    E_all, v_all = [], []
    for c in range(0, nk, 4000):
        kf = rng.random((min(4000, nk - c), 3))
        E, V, vel = tb_bands(m, kf, velocity=True)
        vd = np.real(np.einsum('kiix->kix', vel))                               # eV bohr
        E_all.append(E); v_all.append(np.linalg.norm(vd, axis=-1))
    E = np.concatenate(E_all); vb = np.concatenate(v_all) / HA_EV                # a.u. (Ha bohr / hbar = bohr / t_au)
    vbm, cbm = E[:, :4].max(), E[:, 4:].min()
    edges = np.arange(0.0, emax + de, de); Ec = 0.5 * (edges[1:] + edges[:-1])
    out = dict(E=Ec.tolist())
    for name, kin, vv in (('e', (E[:, 4:18] - cbm).ravel(), vb[:, 4:18].ravel()), ('h', (vbm - E[:, :4]).ravel(), vb[:, :4].ravel())):
        idx = np.digitize(kin, edges) - 1; ok = (idx >= 0) & (idx < len(Ec))
        cnt = np.bincount(idx[ok], minlength=len(Ec)); s = np.bincount(idx[ok], vv[ok], minlength=len(Ec))
        out[f'v_{name}'] = (np.where(cnt > 0, s / np.maximum(cnt, 1), np.nan) * AU_V_MS).tolist()
        out[f'n_{name}'] = cnt.tolist()
    return out


def lindhard_loss(q, w, n_au, m, eta):
    """Im[-1/eps] of a degenerate carrier gas (density n_au bohr^-3, mass m, T = 0 Lindhard, retarded with broadening eta Ha) in a
    background eps_inf (applied by the caller): returns chi0 (complex, a.u.) for arrays q (bohr^-1), w (Ha) broadcast."""
    kF = (3 * np.pi ** 2 * n_au) ** (1 / 3); vF = kF / m
    z = q / (2 * kF); u = (w + 1j * eta) / (q * vF)
    NF = m * kF / np.pi ** 2

    def L(x):
        return (1 - x ** 2) * np.log((x + 1) / (x - 1))
    return -NF * (0.5 + (L(z - u) + L(z + u)) / (8 * z))


class FreeCarrierLoss:
    """Energy-loss rate of a hot carrier (mass m(E) of its band) to a majority hole gas of density N (cm^-3): Ritchie formula
    lambda^-1 = m/(pi E) int dw int_{q-}^{q+} dq/q Im[-1/eps(q,w)], eps = eps_inf - (4 pi / q^2) chi0_Lindhard (mass m_h).
    Tables on (N grid, E grid): rate (1/s) and the CDF of the loss w (eV)."""

    def __init__(self, E, mass, N_grid=(1e17, 3e17, 1e18, 3e18, 1e19, 3e19, 1e20, 3e20), m_h=0.55, eps_inf=11.7, eta_eV=0.010,
                 wmax=1.5, nw=600, nq=400):
        self.E = np.asarray(E, float); self.N = np.asarray(N_grid, float)
        self.w = np.linspace(0.0005, wmax, nw)                                   # eV
        wa = self.w / HA_EV; dw = np.gradient(wa)
        self.rate = {}; self.cdf = {}
        for kind, mk in mass.items():
            R = np.zeros((len(self.N), len(self.E))); C = np.zeros((len(self.N), len(self.E), len(self.w)))
            for iN, N in enumerate(self.N):
                n_au = N * (BOHR_NM * 1e-7) ** 3
                for iE, (Ee, me) in enumerate(zip(self.E, mk)):
                    Ea = Ee / HA_EV
                    if Ea <= wa[0]:
                        continue
                    ok = wa < Ea
                    p = np.sqrt(2 * me * Ea); qm = p - np.sqrt(2 * me * np.maximum(Ea - wa[ok], 0)); qp = p + np.sqrt(2 * me * np.maximum(Ea - wa[ok], 0))
                    t = np.linspace(0, 1, nq)[None, :]
                    lq = np.log(qm)[:, None] + t * (np.log(qp) - np.log(qm))[:, None]   # log-spaced q in [q-, q+]
                    q = np.exp(lq)
                    eps = eps_inf - 4 * np.pi / q ** 2 * lindhard_loss(q, wa[ok][:, None], n_au, m_h, eta_eV / HA_EV)
                    lossf = np.imag(-1.0 / eps)
                    inner = np.trapezoid(lossf, lq, axis=1)                        # int dq/q = int d ln q
                    dl = me / (np.pi * Ea) * inner * dw[ok]                       # d lambda^-1 per w bin (1/bohr)
                    lam = dl.sum()
                    R[iN, iE] = np.sqrt(2 * Ea / me) * lam / AU_T_S
                    c = np.zeros(len(self.w)); c[ok] = np.cumsum(dl); C[iN, iE] = c / c[-1] if c[-1] > 0 else c
            self.rate[kind], self.cdf[kind] = R, C

    def rate_at(self, kind, E, N):
        """Rate (1/s) at energies E and densities N (arrays), log-linear in N, 0 for N below the grid."""
        E = np.asarray(E, float); N = np.asarray(N, float)
        out = np.zeros_like(E)
        ok = N >= self.N[0]
        if not ok.any():
            return out
        x = np.interp(np.log(N[ok]), np.log(self.N), np.arange(len(self.N)))
        i0 = np.clip(np.floor(x).astype(int), 0, len(self.N) - 2); f = x - i0
        r0 = np.array([np.interp(e, self.E, self.rate[kind][i]) for e, i in zip(E[ok], i0)])
        r1 = np.array([np.interp(e, self.E, self.rate[kind][i + 1]) for e, i in zip(E[ok], i0)])
        out[ok] = np.exp((1 - f) * np.log(np.maximum(r0, 1e-30)) + f * np.log(np.maximum(r1, 1e-30)))
        return out

    def sample(self, kind, E, N, rng):
        iN = np.clip(np.searchsorted(self.N, N), 0, len(self.N) - 1)
        iE = np.clip(np.searchsorted(self.E, E), 0, len(self.E) - 1)
        u = rng.random(len(E))
        return np.array([self.w[min(np.searchsorted(self.cdf[kind][a, b], uu), len(self.w) - 1)] for a, b, uu in zip(iN, iE, u)])


class DeviceCascade:
    """Photo-yield of a device surface; see the module docstring. mc: a configured CascadeELF (rates at the measurement T)."""

    DEFAULTS = dict(surface=True, kpar='free', Phi_e=3.15, Phi_h=4.6, dPhi=0.0, m_ox_e=0.5, m_ox_h=1.0, reflect='specular', f_bs=0.0, E_bs=0.2,
                    f_ret=0.8, N_s=0.0, L_nm=100.0, D_x_nm=0.5, d_scale=1.0, v_scale=1.0, bandpass_nm=9.0, fc_scale=1.0)

    def __init__(self, mc, vtab, dtab, fcl=None, seed=17, **par):
        self.mc = mc
        self.p = dict(self.DEFAULTS); self.p.update(par)
        self.vE = np.asarray(vtab['E'], float)
        self.v = {k: np.asarray(vtab[f'v_{n}'], float) for k, n in ((0, 'e'), (1, 'h'))}
        for k in (0, 1):                                                         # fill empty shells (above the band) by nearest value
            vv = self.v[k]; good = np.isfinite(vv)
            self.v[k] = np.interp(self.vE, self.vE[good], vv[good])
        self.dE = np.asarray(dtab['E_eV'], float); self.d = np.asarray(dtab['d_nm'], float)
        self.fcl = fcl
        self.rng = np.random.default_rng(seed)

    # -- helpers ------------------------------------------------------------------------------------------------------------------
    def _speed(self, kind, E):
        return np.interp(E, self.vE, self.v[kind]) * self.p['v_scale']           # m/s

    def _doping(self, z):
        return self.p['N_s'] * np.exp(-np.maximum(z, 0) / self.p['L_nm']) if self.p['N_s'] > 0 else np.zeros_like(z)

    def _iso(self, n):
        return 2 * self.rng.random(n) - 1

    def _transmit(self, kind, E, mu):
        """Emission probability at the interface for kinetic energy E (eV), direction cosine mu (towards the surface, mu < 0)."""
        p = self.p; mc = self.mc
        Phi = (p['Phi_e'] if kind == 0 else p['Phi_h']) - p['dPhi']
        m1 = np.interp(E, mc._grid, mc.mass[kind]); m2 = p['m_ox_e'] if kind == 0 else p['m_ox_h']
        Ep = E * mu ** 2
        if p['kpar'] == 'conserved':      # crystalline-like interface: parallel momentum conserved with effective masses m1 -> m2
            Eox = E - Phi - E * (1 - mu ** 2) * m1 / m2
        else:                             # amorphous oxide (default): normal-energy criterion E mu^2 > Phi (Ning, Osburn & Yu, JAP 48, 286
            Eox = Ep - Phi                # (1977)), parallel motion unchanged; step transmission with the two masses

        ok = (Eox > 0) & (Ep > 0)
        T = np.zeros_like(E)
        k1 = np.sqrt(2 * m1[ok] * Ep[ok]); k2 = np.sqrt(2 * m2 * Eox[ok])
        a, b = k1 / m1[ok], k2 / m2
        T[ok] = 4 * a * b / (a + b) ** 2
        return T

    # -- main ---------------------------------------------------------------------------------------------------------------------
    def photons(self, hw, n, return_diag=False):
        """Simulate n photons of nominal energy hw (eV). Returns the number of extracted electrons per photon (and diagnostics)."""
        mc, p, rng = self.mc, self.p, self.rng
        if p['bandpass_nm'] > 0:                                                  # Gaussian bandpass in wavelength (FWHM)
            lam = HC_EVNM / hw + rng.normal(0, p['bandpass_nm'] / 2.3548, n)
            hws = HC_EVNM / lam
        else:
            hws = np.full(n, float(hw))
        hws = np.maximum(hws, mc.Eg + 1e-6)
        dd = np.interp(hws, self.dE, self.d) * p['d_scale']
        z0 = rng.exponential(dd) if p['surface'] else np.full(n, 1e12)
        Ex = hws - mc.Eg
        Ee, Eh = mc.first_pair(Ex) if mc.first_pair is not None else mc._split2(Ex)
        ev = np.concatenate([np.arange(n)] * 2); kd = np.concatenate([np.zeros(n, int), np.ones(n, int)])
        en = np.concatenate([Ee, Eh]); z = np.concatenate([z0, z0]); mu = self._iso(2 * n)
        first = np.ones(2 * n, bool)
        boost = np.ones(2 * n)
        if mc.band_first:
            for k in (0, 1):
                Ef_, Rf_ = mc.band.first_ratio(k); s = kd == k
                if len(Ef_):
                    boost[s] = np.interp(en[s], Ef_, Rf_)
        pairs = np.ones(n, int); n_ext = np.zeros(n, int)
        diag = dict(esc_e=0, esc_h=0, bs=0, fc_events=0, lost_Dx=0)
        thr = max(mc.Eg, mc.Eth)
        for it in range(200000):
            if not len(en):
                break
            # carriers below threshold are thermalised here: electrons counted unless within D_x of the surface
            stop = en < thr
            if stop.any():
                es = stop & (kd == 0)
                keep_e = es & (z >= p['D_x_nm'])
                np.add.at(n_ext, ev[keep_e], 1)
                diag['lost_Dx'] += int((es & ~keep_e).sum())
                act = ~stop
                ev, kd, en, z, mu, first, boost = ev[act], kd[act], en[act], z[act], mu[act], first[act], boost[act]
                if not len(en):
                    break
            N = self._doping(z)
            gi = np.zeros(len(en)); ge = np.zeros(len(en)); ga = np.zeros(len(en)); gf = np.zeros(len(en)); hwk = np.zeros(len(en))
            for k in (0, 1):
                s = kd == k
                if not s.any():
                    continue
                e = en[s]
                gi[s] = np.interp(e, mc._grid, mc._rate_ee[k]) * np.where(first[s], boost[s], 1.0)
                hk = np.interp(e, mc._grid, mc._hw_walk[k]) if k in mc._hw_walk else np.full(s.sum(), mc.hw)
                hwk[s] = hk
                ge[s] = np.where(e >= hk, np.interp(e, mc._grid, mc._rate_em[k]), 0.0)
                ga[s] = (np.interp(e, mc._grid, mc._rate_ab[k]) if k in mc._rate_ab else mc.n_ph * np.interp(e + mc.hw, mc._grid, mc._rate_em[k]))
                if self.fcl is not None and p['N_s'] > 0:
                    gf[s] = self.fcl.rate_at(k, e, N[s]) * p['fc_scale']
            G = gi + ge + ga + gf
            dead = G <= 0                                                          # no allowed process: stop (as in the bulk walk)
            if dead.any():
                es = dead & (kd == 0) & (z >= p['D_x_nm'])
                np.add.at(n_ext, ev[es], 1)
                act = ~dead
                ev, kd, en, z, mu, first, boost, gi, ge, ga, gf, G, hwk = (a[act] for a in (ev, kd, en, z, mu, first, boost, gi, ge, ga, gf, G, hwk))
                if not len(en):
                    break
            # free flight
            t = rng.exponential(1.0 / G)
            sp = np.where(kd == 0, self._speed(0, en), self._speed(1, en))
            zn = z + mu * sp * t * 1e9
            if p['surface']:
                hit = zn < 0
                if hit.any():
                    idx = np.nonzero(hit)[0]
                    T = np.zeros(len(idx))
                    for k in (0, 1):
                        sk = kd[idx] == k
                        if sk.any():
                            T[sk] = self._transmit(k, en[idx[sk]], mu[idx[sk]])
                    emit = rng.random(len(idx)) < T
                    ie = idx[emit]
                    if len(ie):
                        back = rng.random(len(ie)) < p['f_bs']
                        # backscattered: re-enter hot (energy - E_bs), inward diffuse direction, at the surface
                        ib = ie[back]
                        en[ib] = np.maximum(en[ib] - p['E_bs'], 0.0); mu[ib] = np.sqrt(rng.random(len(ib))); zn[ib] = 0.0
                        diag['bs'] += len(ib)
                        gone = ie[~back]
                        diag['esc_e'] += int((kd[gone] == 0).sum()); diag['esc_h'] += int((kd[gone] == 1).sum())
                        ret = (kd[gone] == 0) & (rng.random(len(gone)) < p['f_ret'])
                        np.add.at(n_ext, ev[gone[ret]], 1)
                        en[gone] = -1.0                                            # removed below
                    refl = idx[~emit]
                    if len(refl):
                        if p['reflect'] == 'specular':
                            mu[refl] = -mu[refl]; zn[refl] = -zn[refl]
                        else:                                                      # diffuse: cosine law inward, remaining path
                            rem = -zn[refl] / np.maximum(-mu[refl], 1e-12)
                            mu[refl] = np.sqrt(rng.random(len(refl))); zn[refl] = mu[refl] * rem
                gone_mask = en < 0
                if gone_mask.any():
                    keep = ~gone_mask
                    ev, kd, en, z, zn, mu, first, boost, gi, ge, ga, gf, G, hwk = (a[keep] for a in (ev, kd, en, z, zn, mu, first, boost, gi, ge, ga, gf, G, hwk))
                    if not len(en):
                        break
            z = zn
            # which event (rates evaluated at the start of the flight; flights are ~nm, much shorter than the doping scale)
            u = rng.random(len(en)) * G
            is_i = u < gi
            is_e = ~is_i & (u < gi + ge)
            is_a = ~is_i & ~is_e & (u < gi + ge + ga)
            is_f = ~is_i & ~is_e & ~is_a
            en[is_e] -= hwk[is_e]; en[is_a] += hwk[is_a]
            mu[is_e | is_a] = self._iso(int((is_e | is_a).sum()))
            if is_f.any():
                N = self._doping(z)
                for k in (0, 1):
                    sk = is_f & (kd == k)
                    if sk.any():
                        en[sk] -= self.fcl.sample(k, en[sk], N[sk], rng)
                diag['fc_events'] += int(is_f.sum())
            first[:] = False
            if is_i.any():
                ii = np.nonzero(is_i)[0]
                w, Ee2, Eh2 = mc._band_collision(en[ii], kd[ii])
                en[ii] = en[ii] - w; mu[ii] = self._iso(len(ii))
                np.add.at(pairs, ev[ii], 1)
                m2 = len(ii)
                ev = np.concatenate([ev, ev[ii], ev[ii]]); kd = np.concatenate([kd, np.zeros(m2, int), np.ones(m2, int)])
                en = np.concatenate([en, Ee2, Eh2]); z = np.concatenate([z, z[ii], z[ii]]); mu = np.concatenate([mu, self._iso(2 * m2)])
                first = np.concatenate([first, np.zeros(2 * m2, bool)]); boost = np.concatenate([boost, np.ones(2 * m2)])
        if return_diag:
            diag['pairs'] = pairs
            return n_ext, diag
        return n_ext


def lewis_pn(n_ext, nmax=3):
    """Lewis et al. observables from extracted-electron counts: p_n = q_n / (1 - q_0) for n = 1..nmax (nmax collects >= nmax)."""
    n_ext = np.asarray(n_ext)
    det = n_ext >= 1
    nd = max(int(det.sum()), 1)
    p = [float(((n_ext == k) if k < nmax else (n_ext >= k)).sum() / nd) for k in range(1, nmax + 1)]
    return dict(p=p, q0=float(1 - det.mean()), n_det=int(det.sum()))


def load_tables(root):
    vt = json.load(open(os.path.join(root, 'data', 'si_ionization', 'si_group_velocity.json')))
    dt = json.load(open(os.path.join(root, 'data', 'si_ionization', 'si_absorption_length.json')))
    return vt, dt
