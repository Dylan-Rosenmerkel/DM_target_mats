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


class CascadeRK(CascadeMC):
    """Cascade with energy-dependent scattering rates from the material's own DOS (random-k / golden-rule model, as in Kane, Phys. Rev.
    159, 624 (1967) and the full-band Monte Carlo literature), replacing the constant p_ii = 1/(1+r) of CascadeMC:

      phonon emission    W_ph(eps) = g_kind(eps - hw)                          (final-state DOS of the carrier)
      impact ionization  W_ii(eps) = A * Phi_kind(eps - E_g)                   (three-particle final-state DOS)
      Phi_e = g_c * g_c * g_v,  Phi_h = g_v * g_c * g_v                         (convolutions; same weights as the energy sharing)

    with constant matrix elements; the DOS is per unit volume (states / eV / A^3, give `volume_A3` of the DOS cell) so that one ratio A
    of squared matrix elements can be transferred between materials. The soft threshold comes out of Phi (no pair below E_g, slow onset
    above); an extra hard threshold E_th (>= E_g) is optional. The number of phonons before an ionization is sampled from the
    cumulative hazard  Lambda(eps) = int h,  h = -ln(1 - P_ii)/hw,  P_ii = W_ii / (W_ii + W_ph)."""

    def __init__(self, Ev, gv, Ec, gc, Eg, hw_ph, A, seed=1, Eth=None, volume_A3=1.0, screening=None):
        super().__init__(Ev, gv, Ec, gc, Eg, hw_ph, r=1.0, seed=seed, Eth=Eth)
        self.A = float(A)
        if screening:                                           # optional 1/eps_inf^2 of the screened Coulomb matrix element
            self.A /= float(screening) ** 2
        E = self.Ec if np.allclose(self.Ec, self.Ev) else self.Ev
        dE = E[1] - E[0]
        gcv = self.gc / volume_A3; gvv = np.interp(E, self.Ev, self.gv, right=0.0) / volume_A3
        gcv = np.interp(E, self.Ec, gcv, right=0.0)
        cv = np.convolve(gcv, gvv)[:len(E)] * dE
        phi = {0: np.convolve(gcv, cv)[:len(E)] * dE, 1: np.convolve(gvv, cv)[:len(E)] * dE}
        self._grid = E
        self._Lam = {}
        for kind, gk in ((0, gcv), (1, gvv)):
            eps = E                                             # carrier kinetic energy grid
            wii = self.A * np.interp(eps - self.Eg, E, phi[kind], left=0.0, right=phi[kind][-1])
            wph = np.interp(eps - self.hw, E, gk, left=0.0, right=0.0)
            P = np.where(eps >= self.Eth, wii / np.maximum(wii + wph, 1e-300), 0.0)
            h = -np.log1p(-np.clip(P, 0.0, 1 - 1e-12)) / self.hw
            self._Lam[kind] = np.concatenate([[0.0], np.cumsum(0.5 * (h[1:] + h[:-1]) * dE)])

    def p_ii(self, kind, eps):
        """Ionization probability per phonon step (diagnostic)."""
        lam = self._Lam[kind]
        h = np.gradient(lam, self._grid)
        return -np.expm1(-np.interp(eps, self._grid, h) * self.hw)

    def pairs(self, E, n_events, inject=None):
        """Pairs per deposit of energy E. inject=0 (1): instead, one hot electron (hole) of KINETIC energy E is injected and the
        pairs it creates are counted (ballistic-electron-emission quantum yield, e.g. Bauer & Ludeke 1994)."""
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
        while len(en):
            if self.discrete:                                        # whole phonon quanta, emission and absorption
                act = en >= max(self.Eg, self.Eth)
                ev, en, kd = ev[act], en[act], kd[act]
                if not len(en):
                    break
                new, ok = self._phonon_walk(en, kd)
                ev, en, kd = ev[ok], new[ok], kd[ok]
                if not len(en):
                    break
                w = self._loss(en, kd)
                Ee2, Eh2 = self._split2(w - self.Eg)
                np.add.at(n, ev, 1)
                ev = np.concatenate([ev, ev, ev]); kd = np.concatenate([kd, np.zeros(len(w), int), np.ones(len(w), int)])
                en = np.concatenate([en - w, Ee2, Eh2])
                continue
            act = en >= max(self.Eg, self.Eth)
            ev, en, kd = ev[act], en[act], kd[act]
            if not len(en):
                break
            new = np.empty_like(en); ok = np.zeros(len(en), bool)
            for kind in (0, 1):
                s = kd == kind
                if not s.any():
                    continue
                lam = self._Lam[kind]
                target = np.interp(en[s], self._grid, lam) - self.rng.exponential(size=s.sum())
                floor = np.interp(max(self.Eg, self.Eth), self._grid, lam)
                ok[s] = target > floor + 1e-12
                new[s] = np.interp(target, lam, self._grid)        # Lambda is non-decreasing; ties resolve to the first grid point
            ev, en, kd = ev[ok], new[ok], kd[ok]
            if not len(en):
                break
            sp = self._split3(kd, en - self.Eg)
            np.add.at(n, ev, 1)
            ev = np.concatenate([ev, ev, ev]); kd = np.concatenate([kd, np.zeros(len(sp), int), np.ones(len(sp), int)])
            en = np.concatenate([sp[:, 0], sp[:, 1], sp[:, 2]])
        return n


HA_EV, BOHR_A, AU_TIME_S = 27.211386245988, 0.529177210903, 2.4188843265857e-17


def ee_kernel(mrp, E_grid_eV, Eg_eV, n_q=96, mass=None):
    """K(E, w) = int_{q-}^{q+} dq/q W(q, w) (atomic units) for a carrier of kinetic energy E losing w, from a material response package
    (W = -Im 1/eps, shell averaged; the large-q tail extends it to ~50 1/A). q+- = sqrt(2mE) +- sqrt(2m(E - w)), with the carrier mass
    m = mass[E] (array on E_grid; default 1, free electron). Only losses w >= E_g create an electron-hole pair.
    Returns (K[E, w], w_grid_eV)."""
    q = np.asarray(mrp.q_invA, float) * BOHR_A                   # 1/bohr
    w = np.asarray(mrp.omega_eV, float)
    W = np.nan_to_num(np.asarray(mrp.elf, float))                # [q, w]
    keep = q > 0
    q, W = q[keep], W[keep]
    lq = np.log(q)
    F = np.concatenate([np.zeros((1, W.shape[1])), np.cumsum(0.5 * (W[1:] + W[:-1]) * np.diff(lq)[:, None], axis=0)])   # int dq/q W
    E = np.asarray(E_grid_eV, float) / HA_EV
    M = np.ones_like(E) if mass is None else np.asarray(mass, float)
    K = np.zeros((len(E), len(w)))
    for j, wj in enumerate(w / HA_EV):
        if wj * HA_EV < Eg_eV:
            continue
        ok = E > wj
        if not ok.any():
            continue
        mm = M[ok]
        qp = np.sqrt(2 * mm * E[ok]) + np.sqrt(2 * mm * (E[ok] - wj)); qm = np.sqrt(2 * mm * E[ok]) - np.sqrt(2 * mm * (E[ok] - wj))
        Fq = lambda x: np.interp(np.log(np.clip(x, q[0], q[-1])), lq, F[:, j]) + W[0, j] * np.log(q[0] / np.minimum(x, q[0]))
        K[ok, j] = np.clip(Fq(qp) - Fq(qm), 0, None)
    return K, w


class CascadeELF(CascadeMC):
    """Impact-ionization cascade with first-principles electron-electron rates from the material's own loss function (dielectric
    formalism: Ritchie 1957, Penn 1987; the inelastic mean free path used for electron transport in solids), replacing the fitted
    matrix-element constant of CascadeRK:

      lambda^-1(E) = 1/(pi E) int_{E_g}^{E} dw int_{q-}^{q+} dq/q W(q, w)                 (atomic units, carrier of kinetic energy E)
      Gamma_ee(E)  = v(E) lambda^-1(E),  v = sqrt(2E)
      Gamma_ph(E)  = pi D^2 g_s(E - hw) / (rho w_ph)        (nonpolar optical-phonon emission, deformation potential D, per-spin DOS
                                                             per volume g_s, mass density rho)

    Per phonon step the carrier ionizes with P = Gamma_ee / (Gamma_ee + Gamma_ph); the energy loss w of an ionization is drawn from
    K(E, w) (single pairs and plasmons, which decay into pairs), the carrier keeps E - w and the new pair shares w - E_g by the joint DOS.
    Holes use the same rates with the valence DOS. One parameter: D (eV/cm), the same for all materials.
    mrp: dmtargets MaterialResponse (with the large-q tail); Ev, gv, Ec, gc: DOS per cell per spin (dos_from_gpaw*), volume_A3: cell
    volume of that DOS, rho_g_cm3: mass density."""

    def __init__(self, mrp, Ev, gv, Ec, gc, Eg, hw_ph, D_eV_cm, volume_A3, rho_g_cm3, seed=1, Eth=None, frohlich=None, effective_mass=False,
                 ii_factor=None, first_pair=None, loss_table=None, discrete_phonons=False, T_K=0.0, phonon_rates=None,
                 first_escape=None, ii_rate=None, band_tables=None, band_blend=None, band_variant='base', band_secondary=False,
                 band_first=False, ii_scale=1.0, phonon_hw_fixed=False):
        """frohlich: optional dict(eps_inf, eps0, hw_LO_eV) adding polar-optical (Froehlich) phonon emission,
        Gamma_LO(E) = (w_LO / v) (1/eps_inf - 1/eps0) ln[(sqrt E + sqrt(E - w_LO)) / (sqrt E - sqrt(E - w_LO))]  (atomic units, m = 1);
        the two phonon channels are combined through their total energy-loss rate.
        effective_mass: carriers move with the energy-dependent density-of-states mass of their own band,
        m(E) = (6 pi^2 N(E))^(2/3) / (2E), N the integrated per-spin DOS per volume (atomic units; -> 1 in the free-electron tail), in the
        ionization kernel (q+-, lambda^-1 = m/(pi E) int int, v = sqrt(2E/m)) and the Froehlich rate; electrons and holes separately.
        ii_factor: optional {0: (E, f_e), 1: (E, f_h)} multiplying the ionization rate of electrons / holes at kinetic energy E (eV):
        the momentum-conserving suppression near threshold from the DFT bands (dmtargets.ii_kspace.rate_factor; 0 below the
        momentum-conserving threshold, 1 well above). None = random-k (the original model).
        phonon_hw_fixed: discrete phonon walk with one quantum hw_ph per event (behaviour before 2026-12-16). Default: with
        phonon_rates, each emission / absorption moves the carrier by the table's rate-weighted mean phonon energy at its energy.
        first_pair: optional callable Ex -> (E_e, E_h) splitting the excess energy of the FIRST pair (dmtargets.first_pair.QSplit:
        vertical for photons, q-resolved for dark matter); None = joint DOS.
        loss_table: optional (E1_grid, w_grid, cdf[E1, w]) energy-loss distribution of an ionizing collision near threshold from the
        momentum-conserving phase space (dmtargets.ii_kspace.loss_table); used for carrier energies inside E1_grid, the loss-function
        kernel above it.
        discrete_phonons: event-by-event carriers losing (emission) or gaining (absorption, occupation n(T)) whole phonon quanta,
        instead of the continuous-loss hazard (matters when hw_ph is a sizeable fraction of E_g: narrow-gap targets); T_K sets n.
        Absorption acts only while the carrier is above the ionization threshold (below it the carrier is thermalized; climbing back
        is thermal generation, i.e. dark current, not signal).
        phonon_rates: optional {kind: (E, Gamma_em, Gamma_ab, hw_mean)} from first-principles electron-phonon couplings
        (dmtargets.eph.energy_tables) replacing the deformation-potential rate (D is then unused).
        first_escape: optional (p, Eb_e, Eb_h): a first-pair electron (hole) with kinetic energy above the interface barrier Eb_e
        (Eb_h) is lost with probability p before it can ionize (UV photons are absorbed within ~5-10 nm of the surface: hot carriers
        cross into the oxide or recombine at the interface). A detector/sample property, not bulk physics; fitted per experiment.
        ii_rate: optional 'published' (or dict(shift_with_gap=bool)) replacing the ionization RATE below its crossing with the
        loss-function rate by the published full-band Si rates (dmtargets.ii_published: Kamakura 1994 electrons, Kunikiyo 1996
        holes; both already momentum-conserving, so ii_factor is not applied where they are used). The energy-loss kernel / loss
        table are unchanged. Si only. Or dict {0: (E, rate_e), 1: (E, rate_h), 'E_lo': 6, 'E_hi': 8}: own k-resolved band rates
        (src/analysis/ii_fullband_gw.py) used below E_lo, log-interpolated to the loss-function rate at E_hi.
        band_tables: dmtargets.ii_band.BandTables (or path); band_variant selects the rate integrand (base, dir, brd<T>, dirbrd<T>) whose
        shell-mean rates replace the ionization rate (as the ii_rate table, E_lo 6 / E_hi 8 eV; band_blend=(E_lo, E_hi) overrides).
        band_secondary: ionizing collisions inside the table draw (w, |q|) from the band integrand and the created pair's split from the
        band pair spectrum (momentum and energy conserving, with overlaps) instead of K(E, w) / loss_table and the joint DOS.
        band_first: the first event of a photo-excited first-pair carrier uses R(E) x the ionization rate (optically weighted states).
        ii_scale: multiplies the ionization rate: float (sensitivity bounds: exchange, GW/BSE loss function) or {kind: (E, factor)}
        (e.g. the umklapp / exact-overlap correction from src/analysis/ii_band_validate.py overlaps), or
        {kind: dict(E=, band=, elf_E=, elf_target=, common=, elf_hold_to=)}: a SPLIT correction of the band -> loss-function blend
        g = (X_band g_band)^(1-a) (X_elf g_elf)^a x common, where X_band(E) = band (exact / Wannier table), X_elf(E) =
        elf_target(E) / g_elf(E) (the exact rate over THIS cascade's loss-function rate, formed here so it always refers to the
        rate actually blended; held at its last value above elf_E[-1], or tapered to 1 by elf_hold_to = (E1, E2)), common(E) =
        corrections of both parts (exchange, local fields). a(E) is the blend weight (0 band ... 1 loss function)."""
        super().__init__(Ev, gv, Ec, gc, Eg, hw_ph, r=1.0, seed=seed, Eth=Eth)
        self.D = float(D_eV_cm)
        if band_tables is not None:
            if isinstance(band_tables, str):
                from dmtargets.ii_band import BandTables
                band_tables = BandTables(band_tables)
            Eb = band_tables.E_sh
            ii_rate = {k: (Eb, band_tables.rate(k, band_variant)[1]) for k in (0, 1)}
            if band_blend is not None:                                    # (E_lo, E_hi) of the band -> loss-function handover
                ii_rate.update(E_lo=float(band_blend[0]), E_hi=float(band_blend[1]))
        self.band, self.band_variant = band_tables, band_variant
        self.band_secondary, self.band_first = bool(band_secondary and band_tables is not None), bool(band_first and band_tables is not None)
        E = self.Ec if np.allclose(self.Ec, self.Ev) else self.Ev
        self._grid = E
        gv_on = np.interp(E, self.Ev, self.gv, right=0.0)
        Eau = np.maximum(E / HA_EV, 1e-12)

        def dos_mass(g):                                          # DOS effective mass from the integrated DOS N(E) (insensitive to the
            gau = g * HA_EV / (volume_A3 / BOHR_A ** 3)              # DOS broadening near the edge): N = (2mE)^(3/2) / (6 pi^2) per spin
            N = np.concatenate([[0.0], np.cumsum(0.5 * (gau[1:] + gau[:-1]) * np.diff(Eau))])
            m = (6 * np.pi ** 2 * N) ** (2.0 / 3.0) / (2 * Eau)
            m[E < 0.3] = np.interp(0.3, E, m)                        # below 0.3 eV the broadened edge dominates: hold the 0.3 eV value
            return np.clip(m, 0.05, 5.0)
        self.mass = {0: dos_mass(self.gc), 1: dos_mass(gv_on)} if effective_mass else {0: np.ones_like(E), 1: np.ones_like(E)}
        dw = None
        self._K, self.gamma_ee, self._cdf = {}, {}, {}
        for kind in (0, 1):
            K, w = ee_kernel(mrp, E, Eg, mass=self.mass[kind])
            dw = np.gradient(w) / HA_EV
            lam_inv = self.mass[kind] * (K * dw[None, :]).sum(1) / (np.pi * Eau)          # 1/bohr
            self.gamma_ee[kind] = np.sqrt(2 * Eau / self.mass[kind]) * lam_inv / AU_TIME_S  # 1/s
            self._K[kind] = K
            cdf = np.cumsum(K * np.gradient(w)[None, :], axis=1)
            self._cdf[kind] = cdf / np.where(cdf[:, -1:] > 0, cdf[:, -1:], 1.0)
        self._w = w
        self.first_pair, self.loss_table, self.first_escape = first_pair, loss_table, first_escape
        self.discrete, self.T_K, self.hw = bool(discrete_phonons), float(T_K), float(hw_ph)
        self.n_ph = 1.0 / np.expm1(hw_ph / (8.617333e-5 * T_K)) if T_K > 0 else 0.0
        self._rate_ee, self._rate_em, self._rate_ab = {}, {}, {}
        self._hw_walk = {}            # discrete walk: energy lost (gained) per emission (absorption) vs carrier energy, per kind
        g_ee = self.gamma_ee[0]
        Dsi = self.D * 1.602176634e-19 / 1e-2                                   # J/m
        rho = rho_g_cm3 * 1e3; wph = hw_ph * 1.602176634e-19 / 1.054571817e-34
        self._Lam = {}
        g_lo = np.zeros_like(E); self.frohlich = frohlich
        if frohlich:
            wlo = frohlich['hw_LO_eV'] / HA_EV; C = 1.0 / frohlich['eps_inf'] - 1.0 / frohlich['eps0']
            ok = Eau > wlo
            ln = np.zeros_like(E)
            ln[ok] = np.log((np.sqrt(Eau[ok]) + np.sqrt(Eau[ok] - wlo)) / (np.sqrt(Eau[ok]) - np.sqrt(Eau[ok] - wlo)))
            g_lo = np.where(ok, wlo / np.sqrt(2 * Eau) * C * ln, 0.0) / AU_TIME_S        # 1/s (m = 1; scaled by sqrt(m) per kind below)
        self.gamma_lo = g_lo
        hw_lo = frohlich['hw_LO_eV'] if frohlich else 0.0
        for kind, g in ((0, self.gc), (1, np.interp(E, self.Ev, self.gv, right=0.0))):
            gs = np.interp(E - hw_ph, E, g, left=0.0, right=0.0) / (volume_A3 * 1e-30) / 1.602176634e-19   # states / (J m^3), one spin
            g_np = np.pi * Dsi ** 2 * gs / (rho * wph)
            glo = g_lo * np.sqrt(self.mass[kind])                    # Froehlich rate scales as sqrt(m) at fixed E
            g_ph = g_np + glo
            hw_eff = np.where(g_ph > 0, (g_np * hw_ph + glo * hw_lo) / np.maximum(g_ph, 1e-300), hw_ph)
            if phonon_rates is not None and kind in phonon_rates:   # first-principles e-ph rates (dmtargets.eph) instead of D
                Et, em, ab, hwt = (np.asarray(x, float) for x in phonon_rates[kind])
                g_ph = np.interp(E, Et, em, left=em[0], right=em[-1])
                hw_eff = np.interp(E, Et, hwt, left=hwt[0], right=hwt[-1])
                self._rate_ab[kind] = np.interp(E, Et, ab, left=ab[0], right=ab[-1])
                if not phonon_hw_fixed:     # 2026-12-16: rate-weighted mean phonon energy of the EPW table (40-54 meV in Si), not hw_ph
                    self._hw_walk[kind] = hw_eff
            g_ee = self.gamma_ee[kind]
            if ii_factor is not None and kind in ii_factor:
                Ef, ff = ii_factor[kind]
                g_ee = g_ee * np.interp(E, Ef, ff, left=0.0, right=1.0)   # factor -> 1 well above threshold (by construction)
            if ii_rate is not None:                                       # published full-band rate below its crossing
                from dmtargets.ii_published import blend
                opt = ii_rate if isinstance(ii_rate, dict) else {}
                if kind in opt:                                           # own table {kind: (E, rate)}: used up to E_lo, log-interp
                    Et, gt = (np.asarray(x, float) for x in opt[kind])  # to the loss-function rate at E_hi, which is kept above
                    E_lo, E_hi = opt.get('E_lo', 6.0), opt.get('E_hi', 8.0)
                    lt_ = np.interp(E, Et, np.log(np.maximum(gt, 1e-30)), left=-69.0)
                    lg_ = np.log(np.maximum(g_ee, 1e-30))
                    a_ = np.clip((E - E_lo) / (E_hi - E_lo), 0, 1)
                    g_pub, Ex = np.where(E < Et[0], 0.0, np.exp((1 - a_) * lt_ + a_ * lg_)), E_hi
                    self._blend_a = getattr(self, '_blend_a', {}); self._blend_a[kind] = a_
                    self._g_elf = getattr(self, '_g_elf', {}); self._g_elf[kind] = g_ee
                else:
                    g_pub, Ex = blend(E, g_ee, kind, Eg=Eg, shift_with_gap=bool(opt.get('shift_with_gap', False)))
                self.ii_cross = getattr(self, 'ii_cross', {}); self.ii_cross[kind] = Ex
                g_ee = g_pub
            if isinstance(ii_scale, dict) and isinstance(ii_scale[kind], dict):     # split band / loss-function correction
                sc = ii_scale[kind]
                a_k = getattr(self, '_blend_a', {}).get(kind, np.ones_like(E))
                g_el = getattr(self, '_g_elf', {}).get(kind, g_ee)
                Xb = np.interp(E, sc['E'], sc['band'])
                eE = np.asarray(sc['elf_E'], float); tgt = np.asarray(sc['elf_target'], float)
                xe_pts = tgt / np.maximum(np.interp(eE, E, g_el), 1e-300)
                Xe = np.interp(E, eE, xe_pts)                                       # held beyond the last exact point
                if sc.get('elf_hold_to') is not None:
                    e1, e2 = sc['elf_hold_to']; t_ = np.clip((E - e1) / (e2 - e1), 0, 1)
                    Xe = np.where(E > e1, Xe * (1 - t_) + t_, Xe)
                cm = np.interp(E, sc['E'], sc['common']) if 'common' in sc else 1.0
                self.ii_split = getattr(self, 'ii_split', {}); self.ii_split[kind] = dict(Xb=Xb, Xe=Xe, a=a_k, common=cm)
                g_ee = g_ee * np.exp((1 - a_k) * np.log(np.maximum(Xb, 1e-300)) + a_k * np.log(np.maximum(Xe, 1e-300))) * cm
            elif isinstance(ii_scale, dict):                             # {kind: (E, factor)}: energy-dependent correction
                Es_, fs_ = (np.asarray(x, float) for x in ii_scale[kind])
                g_ee = g_ee * np.interp(E, Es_, fs_)
            else:
                g_ee = g_ee * float(ii_scale)
            self._rate_ee[kind] = np.where(E >= self.Eth, g_ee, 0.0)
            self._rate_em[kind] = g_ph                                   # emission rate at E (final DOS at E - hw)
            P = np.where(E >= self.Eth, g_ee / np.maximum(g_ee + g_ph, 1e-300), 0.0)
            h = -np.log1p(-np.clip(P, 0.0, 1 - 1e-12)) / hw_eff
            self._Lam[kind] = np.concatenate([[0.0], np.cumsum(0.5 * (h[1:] + h[:-1]) * np.diff(E))])
            if kind == 0:
                self.gamma_ph_e = g_ph

    def _loss(self, en, kd):
        """Energy loss w of an ionizing collision at carrier energy en (eV), sampled from K(en, w) of the carrier kind kd (or, near
        threshold, from the momentum-conserving loss table)."""
        i = np.clip(np.searchsorted(self._grid, en), 0, len(self._grid) - 1)
        u = self.rng.random(len(en))
        j = np.array([np.searchsorted(self._cdf[k][ii], uu) for ii, uu, k in zip(i, u, kd)])
        w = self._w[np.clip(j, 0, len(self._w) - 1)]
        if self.loss_table is not None:
            E1g, wg, cdfs = self.loss_table
            near = en <= E1g[-1]
            for t in np.nonzero(near)[0]:
                kk = int(kd[t]); a = int(np.clip(np.searchsorted(E1g, en[t]), 0, len(E1g) - 1))
                c = cdfs[kk][a]
                if c[-1] > 0:
                    w[t] = wg[min(int(np.searchsorted(c / c[-1], u[t])), len(wg) - 1)]
        return np.clip(w, self.Eg, en)

    def _band_collision(self, en, kd):
        """(w, E_e, E_h) of ionizing collisions: band tables where they apply, K(E, w) / loss_table and the joint-DOS split elsewhere.
        With collision broadening w may fall below E_g (the bath supplies the difference); the created pair then has energy E_g."""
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
        Ee, Eh = self._split2(np.maximum(w - self.Eg, 0.0))
        if self.band_secondary:
            be, bh = self.band.sample_split(np.maximum(w, self.Eg), qb, self.rng)
            ok = np.isfinite(be)
            Ee = np.where(ok, be, Ee); Eh = np.where(ok, bh, Eh)
        return w, Ee, Eh

    def _phonon_walk(self, en, kd, boost=None):
        """Discrete-phonon version of the step between ionizations: each event is an ionization (rate G_ee), a phonon emission
        (G_em(E), lose hw) or an absorption (n G_em(E + hw), gain hw), chosen by their rates. Returns (new energies, ionizes: bool).
        A carrier that cannot ionize and has no allowed transition stops."""
        en = en.copy(); done = np.zeros(len(en), bool); ion = np.zeros(len(en), bool)
        for it in range(100000):
            act = ~done
            if not act.any():
                break
            for kind in (0, 1):
                s = act & (kd == kind)
                if not s.any():
                    continue
                e = en[s]
                gi = np.interp(e, self._grid, self._rate_ee[kind])
                if boost is not None and it == 0:                    # first event of a photo-excited carrier (k memory)
                    gi = gi * boost[s]
                hwk = np.interp(e, self._grid, self._hw_walk[kind]) if kind in self._hw_walk else np.full(len(e), self.hw)
                ge = np.where(e >= hwk, np.interp(e, self._grid, self._rate_em[kind]), 0.0)
                ga = (np.interp(e, self._grid, self._rate_ab[kind]) if kind in self._rate_ab
                      else self.n_ph * np.interp(e + self.hw, self._grid, self._rate_em[kind]))
                tot = gi + ge + ga
                u = self.rng.random(s.sum()) * np.where(tot > 0, tot, 1.0)
                is_i = (u < gi) & (tot > 0)
                is_e = (~is_i) & (u < gi + ge)
                is_a = (~is_i) & (~is_e) & (tot > 0)
                # a carrier that has fallen below the ionization threshold is thermalized: absorbing phonons back up from there is
                # thermal pair generation (dark current, balanced by recombination), not signal -> stop it
                stop = (tot <= 0) | (e < max(self.Eg, self.Eth))
                idx = np.nonzero(s)[0]
                ion[idx[is_i]] = True; done[idx[is_i | stop]] = True
                en[idx[is_e & ~stop]] -= hwk[is_e & ~stop]
                en[idx[is_a & ~stop]] += hwk[is_a & ~stop]
                below = en[idx] < 0
                done[idx[below]] = True; en[idx[below]] = 0.0
        return en, ion

    def pairs(self, E, n_events, inject=None):
        """Pairs per deposit of energy E. inject=0 (1): instead, one hot electron (hole) of KINETIC energy E is injected and the
        pairs it creates are counted (ballistic-electron-emission quantum yield, e.g. Bauer & Ludeke 1994)."""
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
        first = True
        while len(en):
            if self.discrete:                                        # whole phonon quanta, emission and absorption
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
                continue
            act = en >= max(self.Eg, self.Eth)
            ev, en, kd = ev[act], en[act], kd[act]
            if not len(en):
                break
            new = np.empty_like(en); ok = np.zeros(len(en), bool)
            for kind in (0, 1):
                s = kd == kind
                if not s.any():
                    continue
                lam = self._Lam[kind]
                target = np.interp(en[s], self._grid, lam) - self.rng.exponential(size=s.sum())
                floor = np.interp(max(self.Eg, self.Eth), self._grid, lam)
                ok[s] = target > floor + 1e-12
                new[s] = np.interp(target, lam, self._grid)
            ev, en, kd = ev[ok], new[ok], kd[ok]
            if not len(en):
                break
            w = self._loss(en, kd)
            Ee2, Eh2 = self._split2(w - self.Eg)                     # the excitation w becomes one pair, excess shared by the JDOS
            np.add.at(n, ev, 1)
            ev = np.concatenate([ev, ev, ev]); kd = np.concatenate([kd, np.zeros(len(w), int), np.ones(len(w), int)])
            en = np.concatenate([en - w, Ee2, Eh2])
        return n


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


def dos_from_gpaw_ext(calc, width=0.05, npts=4000, emax=60.0, n_unconverged=8):
    """As dos_from_gpaw, without the top n_unconverged bands (left unconverged by fixed_density(convergence={'bands': nb - n})), plus
    e_complete_c / e_complete_v: the energies (above the CBM / below the VBM) up to which every k point has all its bands computed
    (above them the DOS of a band-limited calculation falls off artificially). Returns a dict."""
    nel = int(round(calc.get_number_of_electrons())); nv = nel // 2
    w = calc.get_k_point_weights()
    e = np.array([calc.get_eigenvalues(kpt=k) for k in range(len(w))])
    e = e[:, :e.shape[1] - n_unconverged]
    vbm, cbm = e[:, :nv].max(), e[:, nv:].min()
    E = np.linspace(0.0, emax, npts)

    def dos(levels):
        out = np.zeros_like(E)
        for lv, wt in zip(levels, w):
            out += wt * np.exp(-0.5 * ((E[:, None] - lv[None, :]) / width) ** 2).sum(axis=1)
        return out / (np.sqrt(2 * np.pi) * width)
    return dict(Ev=E, gv=dos([vbm - e[k, :nv] for k in range(len(w))]), Ec=E, gc=dos([e[k, nv:] - cbm for k in range(len(w))]),
                Eg_dft=float(cbm - vbm), e_complete_c=float(e[:, -1].min() - cbm), e_complete_v=float(vbm - e[:, 0].min()))


def extend_dos(E, g, e_complete, emax=60.0, window=2.0, margin=0.5):
    """Continue a conduction DOS above the energy where the computed bands stop (e_complete) with a free-electron tail c*sqrt(E),
    c matched to the mean computed DOS over [e_complete - margin - window, e_complete - margin]. Electrons tens of eV above the CBM
    move in nearly free-electron bands, so this is the natural high-energy limit; below the matching point the DFT DOS is kept.
    Returns (E_new, g_new) on a uniform grid to emax."""
    E = np.asarray(E, float); g = np.asarray(g, float)
    dE = E[1] - E[0]
    En = np.arange(0.0, max(emax, E[-1]) + 0.5 * dE, dE)
    gn = np.interp(En, E, g, right=0.0)
    hi = e_complete - margin
    sel = (E > hi - window) & (E <= hi)
    if hi <= 0 or not sel.any():
        return En, gn
    c = g[sel].mean() / np.sqrt(E[sel]).mean()
    gn = np.where(En > hi, c * np.sqrt(En), gn)
    return En, gn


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
