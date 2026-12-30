"""Doping / free-carrier physics for the Si ionization cascade (plan doc sec. 15). Everything from ab initio inputs: band DOS and
effective masses from the EPW Wannier (PBE) bands, the static dielectric function from the ab initio loss package (exact sum rule),
the ab initio gap; no fitted parameter.

What doping changes, and where:
  * DEPLETED silicon (the CCD bulk, 1e11 /cm^3, and every depleted junction region): no free carriers. Dopants are ionized point
    charges: they scatter hot carriers ELASTICALLY (Brooks-Herring rate ~ N; energy conserved, so the energy-only cascade is
    unchanged) and the depletion field heats carriers negligibly (drift gain / phonon loss ~ 1e-5 at 1e3 V/cm). -> intrinsic yield.
  * NEUTRAL (undepleted) doped silicon (backside contact, gate-side implants if undepleted): free carriers of density n (or p)
      (a) a new energy-loss channel for hot carriers: scattering on the free-carrier gas (single-particle intraband excitations +
          plasmons, hbar w_p ~ 0.2 eV at 1e20): Gamma_fc(E) from the loss function Im[-1/eps_tot(q, w)] of the background
          (eps_bg(q) static, ab initio) plus the finite-T Lindhard response of the carriers (Fischetti, PRB 44, 5527 (1991):
          electron-plasmon scattering in Si);
      (b) extra screening of the ionizing Coulomb interaction (W -> W |eps_bg / (eps_bg + d eps_fc)|^2 at the ionization w);
      (c) band-gap narrowing: static COHSEX of the carrier plasma (Coulomb hole -k_s/eps on the gap, screened exchange of the
          majority band) + second-order carrier-impurity shift of both edges (Berggren & Sernelius, PRB 24, 1971 (1981));
      (d) Pauli blocking / Burstein-Moss: in degenerate n+ (p+) Si the created electron (hole) must lie above the Fermi level.
Units: atomic (Hartree, bohr) inside; eV, cm^-3, Angstrom at the interface.
"""
from __future__ import annotations

import numpy as np

HA = 27.211386245988; BOHR = 0.529177210903; KB = 8.617333262e-5          # eV/K
CM3_TO_AU = (BOHR * 1e-8) ** 3                                             # n [cm^-3] * this = n [bohr^-3]


# ------------------------------------------------------------------------------------------------------------- band inputs
def band_edges_dos(model, N=64, emax=0.6, de=0.002, nv=4, batch=20000):
    """DOS (states / eV / cm^3, both spins) of the conduction band above the CBM and the valence band below the VBM from the
    Wannier bands on an N^3 grid; also DOS masses m_dos(E) = (6 pi^2 n(E))^(2/3) / (2 E) per spin-degenerate parabolic band."""
    from dmtargets.ii_band import tb_bands, grid_frac
    kf = grid_frac(N); E = []
    for s in range(0, len(kf), batch):
        E.append(tb_bands(model, kf[s:s + batch])[0])
    E = np.concatenate(E)
    vbm, cbm = E[:, :nv].max(), E[:, nv:].min()
    vol_cm3 = abs(np.linalg.det(model['A'])) * CM3_TO_AU                 # cell volume (cm^3); A in bohr
    edges = np.arange(0.0, emax + de / 2, de)
    gc, _ = np.histogram((E[:, nv:] - cbm).ravel(), edges); gv, _ = np.histogram((vbm - E[:, :nv]).ravel(), edges)
    norm = 2.0 / (len(kf) * vol_cm3 * de)                                 # 2 spins, per cm^3 per eV
    Ec = 0.5 * (edges[1:] + edges[:-1])
    return dict(E=Ec, gc=gc * norm, gv=gv * norm, cbm=cbm, vbm=vbm)


def dos_mass(E, g, Ecut=0.05):
    """Isotropic DOS mass (m_e) reproducing the integrated DOS up to Ecut: n = (2 m E)^(3/2) / (3 pi^2) (2 spins, a.u.)."""
    n = np.trapezoid(np.where(E <= Ecut, g, 0.0), E) * CM3_TO_AU       # bohr^-3
    return (3 * np.pi ** 2 * n) ** (2 / 3) / (2 * Ecut / HA)


def eps_static_from_elf(q_invA, omega_eV, elf):
    """eps(q, w=0) from the loss function by the exact static sum rule 1/eps(q,0) = 1 - (2/pi) int Im[-1/eps(q,w)] dw / w."""
    w = np.asarray(omega_eV); W = np.asarray(elf); ok = w > 1e-3
    inv = 1.0 - (2 / np.pi) * np.trapezoid(W[:, ok] / w[ok], w[ok], axis=1)
    return np.asarray(q_invA), 1.0 / np.maximum(inv, 1e-6)


# ------------------------------------------------------------------------------------------------------------- statistics
def carrier_density(mu, dos, T):
    """n, p (cm^-3) for a Fermi level mu (eV) measured from the CBM (n) -- p uses the gap: pass mu_v = mu + Eg for holes."""
    E, gc, gv = dos['E'], dos['gc'], dos['gv']
    x = np.clip((E - mu) / (KB * T), -200, 200)
    return np.trapezoid(gc / (1 + np.exp(x)), E)


def neutral_fermi_level(N, kind, dos, T, Eg, E_bind):
    """Fermi level of neutral n- (kind='n') or p-type Si (N donors / acceptors per cm^3) at T: charge balance n + N_A^- = p + N_D^+
    with donor (g=2) / acceptor (g=4) occupancy. Returns dict(mu_c: E_F - E_c (eV), n, p, ionized fraction)."""
    from scipy.optimize import brentq
    def nfun(mu_c):                                  # electrons for E_F at mu_c above the CBM
        return carrier_density(mu_c, dos, T)
    def pfun(mu_c):                                  # holes: E_F at (Eg + mu_c) above the VBM, i.e. -(Eg + mu_c) in hole energy
        return carrier_density(-(Eg + mu_c), dict(E=dos['E'], gc=dos['gv'], gv=None), T)
    def bal(mu_c):
        if E_bind <= 0:                              # above the Mott density: impurity band merged with the band, all ionized
            return nfun(mu_c) - pfun(mu_c) - N if kind == 'n' else nfun(mu_c) - pfun(mu_c) + N
        if kind == 'n':
            ion = N / (1 + 2 * np.exp(np.clip((mu_c + E_bind) / (KB * T), -200, 200)))
            return nfun(mu_c) - pfun(mu_c) - ion
        ion = N / (1 + 4 * np.exp(np.clip((-(Eg + mu_c) + E_bind) / (KB * T), -200, 200)))
        return nfun(mu_c) - pfun(mu_c) + ion
    mu = brentq(bal, -Eg - 0.5, 0.6, xtol=1e-7)
    n, p = nfun(mu), pfun(mu)
    return dict(mu_c=mu, mu_v=-(Eg + mu), n=n, p=p, ionized=(n - p) / N if kind == 'n' else (p - n) / N)


def binding_energy(N, eps0, m_eff, N_mott=None):
    """Effective-mass (hydrogenic) dopant binding R* = 13.6 eV m / eps^2, screened to zero at the Mott density
    N_M = (0.26 / a*)^3 (Mott criterion), E_b(N) = R* (1 - (N / N_M)^(1/3)) below it."""
    Rs = 0.5 * HA * m_eff / eps0 ** 2
    a_star = eps0 / m_eff * BOHR * 1e-8                                   # cm
    NM = (0.26 / a_star) ** 3 if N_mott is None else N_mott
    return max(0.0, Rs * (1 - (N / NM) ** (1 / 3))), Rs, NM


# ------------------------------------------------------------------------------------------------------------- response
def lindhard_im(q, w, n_au, m, T, gv=1):
    """Im chi0 (a.u., per volume) of gv equivalent parabolic valleys of mass m holding density n_au (bohr^-3) in total, at T (K):
    finite-T Lindhard, Im chi0 = -(gv m^2 / (2 pi beta q)) ln[(1 + e^{beta(mu - E-)}) / (1 + e^{beta(mu - E+)})],
    E+- = (m/2)(w/q +- q/(2m))^2 (both spins; T -> 0 gives -m^2 w / (2 pi q) per valley)."""
    from scipy.optimize import brentq
    beta = HA / (KB * T)
    nv = n_au / gv
    def dens(mu):                                    # per valley, both spins: n = (2/(2pi)^3) int d^3k f
        k = np.linspace(0, 40 * np.sqrt(2 * m / beta) + 4 * np.sqrt(2 * m * max(mu, 0)), 4000)
        return np.trapezoid(k ** 2 / (1 + np.exp(np.clip(beta * (k ** 2 / (2 * m) - mu), -700, 700))), k) / np.pi ** 2
    mu = brentq(lambda x: dens(x) - nv, -60 / beta + np.log(max(nv, 1e-300)) / beta * 0, 10.0, xtol=1e-14) \
        if nv > 0 else -1e3
    q = np.asarray(q, float); w = np.asarray(w, float)
    Em = 0.5 * m * (w / q - q / (2 * m)) ** 2; Ep = 0.5 * m * (w / q + q / (2 * m)) ** 2
    lnr = np.logaddexp(0, beta * (mu - Em)) - np.logaddexp(0, beta * (mu - Ep))
    return -gv * m ** 2 / (2 * np.pi * beta * q) * lnr, mu


def lindhard_re(q, w, n_au, m, T, gv=1, mu=None):
    """Re chi0 (a.u.) by the exact angular integral (no Kramers-Kronig, so small q is resolved):
    Re chi0 = -(gv m / (2 pi^2 q)) int dk k f(k) ln|(w^2 - (b + a)^2) / (w^2 - (b - a)^2)|, a = k q / m, b = q^2 / (2m)
    (w = 0: the static Lindhard function -(m / (pi^2 q)) int dk k f ln|(2k + q)/(2k - q)| per valley, both spins)."""
    beta = HA / (KB * T)
    kmax = 30 * np.sqrt(2 * m / beta) + 6 * np.sqrt(2 * m * max(mu, 0.0))
    k = np.linspace(1e-9, kmax, 3000)
    f = 1 / (1 + np.exp(np.clip(beta * (k ** 2 / (2 * m) - mu), -700, 700)))
    a = k[None, :] * q / m; b = q ** 2 / (2 * m); W = np.asarray(w, float)[:, None]
    num = np.abs(W ** 2 - (b + a) ** 2); den = np.abs(W ** 2 - (b - a) ** 2)
    L = np.log(np.maximum(num, 1e-300) / np.maximum(den, 1e-300))
    return -gv * m / (2 * np.pi ** 2 * q) * np.trapezoid(k * f * L, k, axis=1)


def chi_free(q, w_grid, n_au, m, T, gv=1):
    """chi0(q, w) (complex): finite-T Lindhard, Im analytic, Re by the angular k integral."""
    im, mu = lindhard_im(q, np.maximum(w_grid, 1e-12), n_au, m, T, gv)
    im = np.where(np.asarray(w_grid) > 0, im, 0.0)
    re = lindhard_re(q, w_grid, n_au, m, T, gv, mu)
    return re + 1j * im, mu


class FreeCarriers:
    """Free-carrier gas of one kind in the ab initio background: eps_tot(q, w) = eps_bg(q) - v(q) sum_b chi_b(q, w)."""
    def __init__(self, n_cm3, kind, masses, T, eps_bg, nw=1200, wmax_eV=3.0, nq=96):
        """masses: list of (m, gv, fraction of the carriers) per band (electrons: [(m_d per valley, 6, 1)]; holes: heavy/light);
        eps_bg: (q_invA, eps0(q)) from eps_static_from_elf."""
        self.n, self.kind, self.T = n_cm3, kind, T
        self.w = np.linspace(0, wmax_eV / HA, nw)
        qa, ea = eps_bg
        self.q = np.geomspace(1e-4, 3.0, nq)                                 # bohr^-1
        self.eps_bg = np.interp(self.q / BOHR, qa, ea, left=ea[0], right=ea[-1])
        n_au = n_cm3 * CM3_TO_AU
        chi = np.zeros((nq, nw), complex); self.mu = []
        for (m, gv, fr) in masses:
            for i, q in enumerate(self.q):
                c, mu = chi_free(q, self.w, fr * n_au, m, T, gv)
                chi[i] += c
            self.mu.append(mu * HA)
        self.chi = chi
        self.eps = self.eps_bg[:, None] - (4 * np.pi / self.q[:, None] ** 2) * chi
        self.loss = np.imag(-1.0 / self.eps)                                 # free-carrier loss function (w < E_g): continuum
        self.ks2 = -4 * np.pi * np.real(chi[0, 0]) / self.eps_bg[0]         # Thomas-Fermi/Debye k_s^2 (bohr^-2), from chi(q->0, 0)
        # undamped plasmon below the pair continuum: Im(-1/eps) = pi delta(w - w_pl) / |d Re eps / dw| (a delta the w grid misses)
        self.pole_w = np.full(nq, np.nan); self.pole_R = np.zeros(nq)
        re, im = np.real(self.eps), np.imag(self.eps)
        for i in range(nq):
            up = np.nonzero((re[i, :-1] < 0) & (re[i, 1:] >= 0))[0]
            for j in up[:1]:
                if abs(im[i, j]) < 1e-3 * abs(re[i, 0]) and abs(im[i, j + 1]) < 1e-3 * abs(re[i, 0]):
                    t = -re[i, j] / (re[i, j + 1] - re[i, j])
                    self.pole_w[i] = self.w[j] + t * (self.w[j + 1] - self.w[j])
                    self.pole_R[i] = np.pi / ((re[i, j + 1] - re[i, j]) / (self.w[j + 1] - self.w[j]))

    def fsum(self, i=0):
        """(2/pi) int w Im[-1/eps] dw (continuum + pole) vs the background-screened sum rule Omega^2 / eps_bg^2 (Omega^2 = 4 pi n/m
        summed over bands) at q index i -- a check of the response (returns the ratio given the bands' n/m)."""
        cont = np.trapezoid(self.w * self.loss[i], self.w)
        pole = 0.0 if np.isnan(self.pole_w[i]) else self.pole_w[i] * self.pole_R[i]
        return 2 / np.pi * (cont + pole)

    def plasmon_eV(self):
        """Long-wavelength plasmon: peak of the loss function at the smallest q."""
        return HA * self.pole_w[0] if np.isfinite(self.pole_w[0]) else HA * self.w[np.argmax(self.loss[0])]

    def loss_rate(self, E_eV, m_hot, wcap_eV=1.0):
        """(Gamma_em, P_net): emission event rate (1/s) and NET energy-loss rate (eV/s) of a hot carrier of kinetic energy E and
        band mass m_hot on the free-carrier gas: Gamma = (2/pi)(m/k) int dq/q int dw (1 + n_B) Im[-1/eps], kinematics
        0 < w <= q k/m - q^2/(2m) (a.u.); absorption (n_B) subtracted in P_net; plasmon pole included. Only transfers w <= wcap
        count as LOSS: a larger transfer gives the struck free carrier enough energy to ionize itself (it is a new hot carrier,
        not heat); wcap ~ the ionization threshold, varied as a systematic."""
        AU_T = 2.4188843265857e-17
        k = np.sqrt(2 * m_hot * E_eV / HA)
        beta = HA / (KB * self.T)
        nb = 1.0 / np.expm1(np.clip(beta * np.maximum(self.w, 1e-12), 1e-12, 700))
        G = 0.0; P = 0.0
        for i, q in enumerate(self.q):
            if q >= 2 * k:
                break
            wmax = q * k / m_hot - q ** 2 / (2 * m_hot)
            wtop = min(wmax, wcap_eV / HA)
            s = (self.w > 0) & (self.w <= wtop)
            dq = (self.q[min(i + 1, len(self.q) - 1)] - self.q[max(i - 1, 0)]) / 2
            if s.sum() > 1:
                G += dq / q * np.trapezoid(((1 + nb) * self.loss[i])[s], self.w[s])
                P += dq / q * np.trapezoid((self.w * self.loss[i])[s], self.w[s])
            wp = self.pole_w[i]
            if np.isfinite(wp) and wp <= wtop:
                nbp = 1.0 / np.expm1(min(beta * wp, 700))
                G += dq / q * (1 + nbp) * self.pole_R[i]; P += dq / q * wp * self.pole_R[i]
        pref = 2 / np.pi * m_hot / k
        return pref * G / AU_T, pref * P * HA / AU_T


def bgn(carriers: FreeCarriers, N_ion_cm3, eps_inf, m_maj, m_min, T, N_mott):
    """Band-gap narrowing (eV, positive = gap shrinks) of NEUTRAL doped Si in the RPA (GW-type, Berggren & Sernelius PRB 24, 1971):
      * correlation of each band edge with the carrier plasma, dynamic:
          Sigma_c(b) = -(2/pi) int dq (1/pi) int dw L_fc(q, w) / (w + q^2 / (2 m_b))     (continuum + plasmon pole)
        (static limit m_b -> inf gives the Coulomb hole -k_s / (2 eps); the finite recoil removes the known overestimate);
      * bare exchange of the majority band with its own carriers (same valley, same spin): -int d^3k/(2pi)^3 f(k) 4 pi/(eps k^2),
        screened by the occupied-intermediate-state part of the majority correlation, -f/(w - e_q) (GW, so no double counting);
      * second-order carrier-impurity shift of both edges, -N_I 4 pi (m_c + m_v) / (eps^2 k_s^3), only on the metallic side
        (N >= N_Mott; below it the perturbation series fails and the carriers are bound/hopping -- BGN there is a few meV).
    m_maj: (m, gv, fraction) of the majority band; m_min: minority band mass."""
    ks = np.sqrt(max(carriers.ks2, 1e-30))
    beta = HA / (KB * T); mu_maj = carriers.mu[0] / HA
    corr = []
    for ib, mb in enumerate((m_maj[0], m_min)):
        tot = 0.0
        for i, q in enumerate(carriers.q):
            dq = (carriers.q[min(i + 1, len(carriers.q) - 1)] - carriers.q[max(i - 1, 0)]) / 2
            eq = q ** 2 / (2 * mb)
            # GW at the band edge: [(1 - f)/(w + e_q) - f/(w - e_q)] (intermediate state k - q empty / occupied). The occupied
            # (majority) term screens the bare exchange; principal value at w = e_q (cells within dw skipped)
            fq = 1 / (1 + np.exp(np.clip(beta * (eq - mu_maj), -700, 700))) if ib == 0 else 0.0
            ww = carriers.w; dwc = ww[1] - ww[0]
            dd = ww - eq; pv = np.where(np.abs(dd) > dwc, 1.0 / np.where(np.abs(dd) > dwc, dd, 1.0), 0.0)
            kern = (1 - fq) / (ww + eq) - fq * pv
            tot += dq * np.trapezoid(carriers.loss[i] * kern, ww) / np.pi
            if np.isfinite(carriers.pole_w[i]):
                wpl = carriers.pole_w[i]
                tot += dq * carriers.pole_R[i] * ((1 - fq) / (wpl + eq) - (fq / (wpl - eq) if abs(wpl - eq) > dwc else 0.0)) / np.pi
        corr.append(-(2 / np.pi) * tot)
    m, gv, fr = m_maj
    mu = mu_maj
    k = np.linspace(1e-9, 30 * np.sqrt(2 * m / beta) + 6 * np.sqrt(2 * m * max(mu, 0)), 6000)
    f = 1 / (1 + np.exp(np.clip(beta * (k ** 2 / (2 * m) - mu), -700, 700)))
    sx = (4 * np.pi / eps_inf) * np.trapezoid(f, k) / (2 * np.pi ** 2)       # int d^3k/(2pi)^3 f 4pi/(eps k^2), one spin
    N_ion = N_ion_cm3 if N_ion_cm3 >= N_mott else 0.0
    imp = N_ion * CM3_TO_AU * 4 * np.pi * (m_maj[0] + m_min) / (eps_inf ** 2 * ks ** 3) if N_ion > 0 else 0.0
    total = -(corr[0] + corr[1]) + sx + imp
    return dict(corr_maj=-corr[0] * HA, corr_min=-corr[1] * HA, sx=sx * HA, imp=imp * HA, total=total * HA,
                coh_static=ks / eps_inf * HA, ks_invA=ks / BOHR)


# ------------------------------------------------------------------------------------------------------------- device adapter
def loss_spectrum(fc: FreeCarriers, E_eV, m_hot, wcap_eV=1.0):
    """Emission spectrum dGamma/dw (1/s per eV) of a hot carrier on the free-carrier gas on the w grid of fc (eV), up to wcap
    (continuum + plasmon pole binned into its w cell). Same integrand as FreeCarriers.loss_rate."""
    AU_T = 2.4188843265857e-17
    k = np.sqrt(2 * m_hot * E_eV / HA); beta = HA / (KB * fc.T)
    w = fc.w; nb = 1.0 / np.expm1(np.clip(beta * np.maximum(w, 1e-12), 1e-12, 700))
    spec = np.zeros(len(w)); dw = w[1] - w[0]
    for i, q in enumerate(fc.q):
        if q >= 2 * k:
            break
        wtop = min(q * k / m_hot - q ** 2 / (2 * m_hot), wcap_eV / HA)
        dq = (fc.q[min(i + 1, len(fc.q) - 1)] - fc.q[max(i - 1, 0)]) / 2
        s = (w > 0) & (w <= wtop)
        spec[s] += dq / q * ((1 + nb) * fc.loss[i])[s]
        wp = fc.pole_w[i]
        if np.isfinite(wp) and wp <= wtop:
            j = min(int(round(wp / dw)), len(w) - 1)
            spec[j] += dq / q * (1 + 1.0 / np.expm1(min(beta * wp, 700))) * fc.pole_R[i] / dw
    pref = 2 / np.pi * m_hot / k
    return w * HA, pref * spec / AU_T / HA                                     # eV, 1/(s eV)


class FreeCarrierTables:
    """Drop-in replacement for dmtargets.device_cascade.FreeCarrierLoss built from THIS module's ab initio physics (finite-T
    Lindhard in the ab initio background, plasmon pole, w <= wcap), so the device model and the bulk doping model share one
    free-carrier treatment. Interface: rate_at(kind, E, N), sample(kind, E, N, rng); bgn_at(N) (RPA BGN, eV).
    E: hot-carrier energy grid (eV); mass: {kind: band mass array on E} (as the device code passes); dop: 'p' or 'n'."""
    def __init__(self, E, mass, dop, inputs, T, N_grid=(1e17, 3e17, 1e18, 3e18, 1e19, 3e19, 1e20, 3e20), wcap_eV=1.0, nw=1500,
                 wmax_eV=1.5, nq=60):
        self.E = np.asarray(E, float); self.N = np.asarray(N_grid, float); self.dop = dop; self.T = T; self.wcap = wcap_eV
        I = inputs; eps_inf = I['ea'][0]
        self.rate = {k: np.zeros((len(self.N), len(self.E))) for k in mass}; self.cdf = {}; self.bgn = np.zeros(len(self.N))
        self.meta = []
        for iN, N in enumerate(self.N):
            Eb, Rs, NM = binding_energy(N, eps_inf, I['mc'])
            st = neutral_fermi_level(N, dop, I['dos'], T, I['Eg'], Eb)
            if dop == 'n':
                nfree = st['n']; bands = [(I['md'], 6, 1.0)]; m_min = sum(m ** 1.5 for m in I['mh']) ** (2 / 3)
            else:
                nfree = st['p']; w3 = np.array(I['mh']) ** 1.5; bands = [(mm, 1, f) for mm, f in zip(I['mh'], w3 / w3.sum())]
                m_min = I['md']
            fc = FreeCarriers(nfree, dop, bands, T, (I['qa'], I['ea']), nw=nw, wmax_eV=wmax_eV, nq=nq)
            self.bgn[iN] = bgn(fc, N * st['ionized'], eps_inf, bands[0], m_min, T, NM)['total']
            self.meta.append(dict(N=N, free=nfree, ionized=st['ionized'], plasmon_eV=fc.plasmon_eV(), bgn_eV=self.bgn[iN]))
            for kind, mk in mass.items():
                C = np.zeros((len(self.E), nw))
                for iE, (Ee, me) in enumerate(zip(self.E, mk)):
                    if Ee <= 0.01:
                        continue
                    wv, sp = loss_spectrum(fc, Ee, float(me), wcap_eV)
                    c = np.cumsum(sp) * (wv[1] - wv[0])
                    self.rate[kind][iN, iE] = c[-1]
                    C[iE] = c / c[-1] if c[-1] > 0 else c
                self.cdf.setdefault(kind, np.zeros((len(self.N), len(self.E), nw)))[iN] = C
            self.w = wv

    def rate_at(self, kind, E, N):
        E = np.asarray(E, float); N = np.asarray(N, float); out = np.zeros_like(E)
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

    def bgn_at(self, N):
        return float(np.interp(np.log(max(N, self.N[0])), np.log(self.N), self.bgn)) if N >= self.N[0] else 0.0
