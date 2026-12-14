"""Charge-collection-efficiency (CCE) models of the CCD back contact, following the H0-H3 classification of the DAMIC-M PCC
systematics study (P. Perez Cobo, collaboration meeting 23-27 Nov 2026). Our own implementation, 2026-11-26.

Physics. Holes created at depth z' below the Si/coating interface (in the n+ phosphorus-doped back contact) diffuse, drift and
recombine. The collection probability phi(z') = CCE(z') = P(hole reaches the depleted bulk | z') obeys the adjoint (Donolato)
continuity equation. For minority holes in a quasi-neutral n-type region the drift is set by the equilibrium hole density
p0 = n_ie^2 / n (n_ie: effective intrinsic density incl. band-gap narrowing; n: free electrons), and
    (1/p0) d/dz [ p0 D dphi/dz ] - phi / tau = 0,          D dphi/dz (0) = S phi(0),     phi(L) = 1,
where L is the depth at which the doping meets the depleted bulk. The models differ only in p0(z):
    H0  diffusion only:            p0 = const               (no built-in field)
    H1  ideal built-in field:      p0 ~ 1 / N_D             (complete ionization, no band-gap narrowing)
    H2  reference at 135 K:        p0 ~ exp(dEg_Slotboom/kT) / N_D+   (incomplete ionization + Slotboom BGN)
    H3  alternative at 135 K:      p0 ~ exp(dEg_delAlamo/kT) / N_D+   (incomplete ionization + del Alamo BGN)
Band-gap narrowing (BGN) raises p0 where the doping is high and so pushes holes TOWARD the heavily doped surface; at 135 K
(kT = 11.6 meV) it rivals the doping-gradient field (kT per e-fold), so H2/H3 collect much less near the surface than H1.
Material models: Arora hole mobility (T-dependent), Auger (C = 2.8e-31 cm^6/s, eeh, on the free-electron density of the
model's own statistics: Boltzmann ionization for H2/H3, Fermi-Dirac + Mott for H2fd/H3fd/H4; fixed 2026-12-14, before which
H4 used the Boltzmann density, which saturates near Nc and undercounts n by up to x9 at the 3e20 cm^-3 interface concentration) + SRH lifetime, P donor ionization energy
45 meV reduced as 1 / (1 + (N/3e18)^2) (Altermatt-like), Boltzmann statistics (degeneracy neglected).
Geometry and doping (user, 2026-11-26 and 2026-12-14; back-side ToF-SIMS, docs/ccd_discovery_summary-2/figures/tofsims_back.png).
From the outer back surface in: oxides / ISDP poly / nitride / ISDP gettering poly lying directly on the Si (~1 um of poly in all).
The ~3e20 cm^-3 SIMS plateau is the gettering poly: the phosphorus source, and the ohmic contact through which the front-side
substrate voltage reaches the back. Everything above the Si is dead. In this model the poly enters only through the boundary
condition at z' = 0: an ohmic contact holds the carriers at equilibrium, so minority holes that reach it are lost at the fastest
rate the interface allows, the thermionic (Richardson) velocity S = s_ohmic(T) = sqrt(kT / 2 pi m*_h) ~ 2e6 cm/s at 135 K
(m*_h = 0.66 m0, the hole Richardson constant of Si). The Fe-55 collection depths do not depend on S (1e3 cm/s to infinity:
< 0.02 um), but the collection at the very interface does (eta(0) from 4e-2 at 1e3 cm/s to 4e-6 at infinity) and with it the
few-electron feed of surface sources (x300 over that range); production uses s_ohmic(T). The
crystalline Si starts D_STACK_UM = 1.45 um below the outer surface and holds only the phosphorus that diffused in from the poly:
there is NO plateau inside the Si.
Fe-55 collection depths: the user's 10/50/90 % points 1.7/3.1/4.0 um (FE55_OUTER_UM) are counted from the OUTER surface, so in
this model's coordinate they sit at FE55_OUTER_UM - D_STACK_UM = 0.25/1.65/2.55 um. (Until 2026-12-14 they were applied at z'
itself, i.e. from the poly/Si interface; with the measured SIMS slope that cannot be fitted, rms >= 0.59 um.)
Profiles: sims_doping_table() = the digitized SIMS in the Si (to its end, 2.42 um, ~3e19) plus an exponential tail lam2 beyond
it (the production H4 calibration, src/analysis/pcc_h4_calibrate.py); doping() = the analytic two-slope form (lam1 to n_kink,
then lam2), kept for sensitivity studies.
"""
from __future__ import annotations

import numpy as np

KB = 8.617333e-5           # eV/K
T_DEF = 135.0
N_BULK = 1.15e11
D_STACK_UM = 1.45          # poly/Si interface below the outer back surface: SIMS P starts to fall and the interfacial SiO2Cs2+ bump
                           # sits at ~1.40-1.45 um (Si-calibrated depth axis; the oxide/nitride layers above carry ~30 % error)
FE55_OUTER_UM = (1.7, 3.1, 4.0)   # user's Fe-55 10/50/90 % collection depths, counted from the OUTER surface (user, 2026-12-14)
FE55_SI_UM = tuple(round(v - D_STACK_UM, 6) for v in FE55_OUTER_UM)   # the same points below the poly/Si interface (z')
SIMS_END_UM = 2.42         # last reliable digitized SIMS depth (~3e19 cm^-3); beyond it the tail is the e-folding lam2
M_RICHARDSON_H = 0.66       # hole Richardson mass of Si, A**/A0 (Sze & Ng, Physics of Semiconductor Devices, 3rd ed., Table 3.3)


def s_ohmic(T=T_DEF, m_rel=M_RICHARDSON_H):
    """Recombination velocity (cm/s) of an ideal ohmic contact for minority holes: the thermionic-emission (Richardson)
    velocity sqrt(kT / 2 pi m*), the largest flux per unit excess density an interface can absorb. 2.2e6 cm/s at 135 K."""
    kT_J = KB * T * 1.602176634e-19
    return float(np.sqrt(kT_J / (2 * np.pi * m_rel * 9.1093837e-31)) * 100.0)


def sims_doping_table(lam2, d=D_STACK_UM, z_grid=None, z_sims_end=SIMS_END_UM, path=None):
    """(z', N) table for doping(table=...): the digitized back-side SIMS (data/pcc/sims_back_P_digitized.json, made by
    src/analysis/sims_back_digitize.py; 5-pixel running mean in log N) from the poly/Si interface at outer depth d down to
    z_sims_end, then N_end exp(-(z' - z'_end)/lam2). N excludes N_BULK (doping() adds it)."""
    import json
    import os
    from .paths import REPO
    if z_grid is None:
        z_grid = np.linspace(0.0, 8.0, 1601)
    dat = json.load(open(path or os.path.join(REPO, 'data', 'pcc', 'sims_back_P_digitized.json')))
    zs, Ns = np.array(dat['depth_um']), np.array(dat['P_cm3'])
    lg = np.convolve(np.log(Ns), np.ones(5) / 5, mode='same')
    m = (zs > 1.0) & (zs <= z_sims_end)
    zs, Ns = zs[m] - d, np.exp(lg[m])
    keep = zs >= 0
    zz, NN = zs[keep], Ns[keep]
    if zz[0] > 1e-9:
        zz, NN = np.r_[0.0, zz], np.r_[np.exp(np.interp(0.0, zs, np.log(Ns))), NN]
    tail = z_grid[z_grid > zz[-1]]
    return np.r_[zz, tail], np.r_[NN, NN[-1] * np.exp(-(tail - zz[-1]) / lam2)]


def doping(z, lam1=0.47, lam2=0.7, n_s=3e20, n_kink=3e19, table=None, z_p=0.0):
    """Net donor density (cm^-3) vs depth z' (um) below the poly/Si interface, in the crystalline Si. Default: the diffusion tail
    from the poly source, n_s at the interface, e-folding lam1 down to n_kink, then lam2 (no plateau in the Si: the SIMS plateau is
    the poly). table=(z_tab, N_tab) instead gives an arbitrary profile (log-interpolated; e.g. a diffusion simulation,
    analysis/p_diffusion_profile.py). z_p > 0 (a flat n_s layer inside the Si) is unphysical for this device and is kept only to
    reproduce calculations made before 2026-12-14."""
    z = np.asarray(z, float)
    if table is not None:
        zt, Nt = (np.asarray(a, float) for a in table)
        return 10 ** np.interp(z, zt, np.log10(np.maximum(Nt, 1.0)), right=0.0) * (z <= zt[-1]) + N_BULK
    z_k = z_p + lam1 * np.log(n_s / n_kink)
    N = np.where(z < z_p, n_s, np.where(z < z_k, n_s * np.exp(-(z - z_p) / lam1), n_kink * np.exp(-(z - z_k) / lam2)))
    return N + N_BULK


def ionized(N, T=T_DEF):
    """Free electrons n = N_D+ from charge neutrality, 2 (n/Nc) exp(Ed/kT) n^2-term (Boltzmann)."""
    Nc = 2.8e19 * (T / 300.0) ** 1.5
    Ed = 0.045 / (1 + (N / 3e18) ** 2)
    a = 2 * np.exp(Ed / (KB * T)) / Nc
    return (-1 + np.sqrt(1 + 4 * a * N)) / (2 * a)


def bgn_slotboom(N):
    x = np.log(N / 1.3e17)
    return 9.0e-3 * (x + np.sqrt(x * x + 0.5))


def bgn_delalamo(N):
    return np.where(N > 7e17, 18.7e-3 * np.log(np.maximum(N, 7e17) / 7e17), 0.0)


def mobility_p(N, T=T_DEF):
    t = T / 300.0
    return 54.3 * t ** -0.57 + 1.36e8 * T ** -2.23 / (1 + (N / (2.35e17 * t ** 2.4)) ** (0.88 * t ** -0.146))


def lifetime_p(n, N, C_auger=2.8e-31):
    """Minority-hole lifetime (s): eeh Auger C n^2 on the free-electron density n, plus an empirical doping-dependent SRH term.
    C_auger: a number (cm^6/s) or a callable C(n) for a density-dependent coefficient (e.g. screening of phonon-assisted Auger)."""
    C = C_auger(n) if callable(C_auger) else C_auger
    return 1.0 / (C * n ** 2 + (1 + N / 5e16) / 1e-5)


def free_electrons_fd(N, T=T_DEF):
    """Free-electron density (cm^-3) from Fermi-Dirac statistics with incomplete ionization and the Mott transition (fermi_eta)."""
    eta, Nc = fermi_eta(np.asarray(N, float), T)
    return Nc * fermi_eta.__F12__(eta)


def fermi_eta(N, T=T_DEF):
    """Reduced Fermi level eta = (E_F - E_c)/kT from charge neutrality with Fermi-Dirac statistics and incomplete ionization
    (Altermatt model: only a fraction b(N) of the donors is localized; above the Mott transition all are ionized):
    Nc F_1/2(eta) = N_D [1 - b(N) / (1 + exp(-eta - Ed/kT) / 2)].  F_1/2 via the Bednarczyk-Bednarczyk approximation (error < 0.4 %)."""
    N = np.asarray(N, float)
    Nc = 2.8e19 * (T / 300.0) ** 1.5; kT = KB * T
    Ed = 0.0455 / (1 + (N / 3e18) ** 2)
    b_loc = 1.0 / (1 + (N / 6e18) ** 2.3)       # Altermatt et al. (2006): fraction of P donors still localized (Mott transition)

    def F12(e):
        a = e ** 4 + 33.6 * e * (1 - 0.68 * np.exp(-0.17 * (e + 1) ** 2)) + 50
        return 1.0 / (np.exp(-e) + 3 * np.sqrt(np.pi) / 4 * a ** (-3 / 8))
    fermi_eta.__F12__ = F12
    lo = np.full_like(N, -60.0); hi = np.full_like(N, 60.0)
    for _ in range(80):
        m = 0.5 * (lo + hi)
        f = Nc * F12(m) - N * (1 - b_loc / (1 + np.exp(np.minimum(-m - Ed / kT, 700)) / 2))
        lo = np.where(f < 0, m, lo); hi = np.where(f >= 0, m, hi)
    return 0.5 * (lo + hi), Nc


E2 = 14.39964 / 11.7         # e^2 / (4 pi eps0 eps_r), eV A
HB2M = 3.80998               # hbar^2 / (2 m_e), eV A^2
M_DV, N_VALLEY, M_H = 0.321, 6, 0.55   # Si electron DOS mass per valley (ml mt^2)^(1/3), valleys, hole DOS mass


def bgn_manybody(N, T=T_DEF, return_parts=False):
    """Band-gap narrowing of n-type Si from jellium many-body theory (no fitted coefficient):
      exchange   : screened Hartree-Fock self-energy of the conduction-band edge from the electrons of its own valley (FD occupation,
                   n/6 per valley, isotropic DOS mass 0.321):  Sigma_x = -(2/pi) (e^2/eps) int dk k^2 f(k) / (k^2 + ks^2)
      Coulomb hole: each band edge sits in the carriers' screening hole; dynamic single plasmon-pole screening with the recoil of
                   that edge's carrier (electron 0.321, hole 0.55); reduces to the static COHSEX -e^2 ks/(2 eps) without recoil
      impurities : second-order shift of each band edge by the random screened donor potential,
                   -2 pi N+ (e^2/eps)^2 / ((hbar^2/2m) ks^3), with the electron (0.321) and hole (0.55) masses; capped at the
                   Coulomb-hole magnitude where second order fails (weak screening, low density)
      screening  : ks^2 = 4 pi (e^2/eps) dn/dmu, dn/dmu = (Nc/kT) F_-1/2(eta): Thomas-Fermi when degenerate, Debye when not.
    Returns the gap shrinkage in eV (positive)."""
    N = np.atleast_1d(np.asarray(N, float))
    eta, Nc = fermi_eta(N, T); kT = KB * T
    de = 1e-3
    F12 = lambda e: (fermi_eta.__F12__(e))
    n = Nc * F12(eta)                                            # cm^-3
    dndmu = Nc * (F12(eta + de) - F12(eta - de)) / (2 * de) / kT  # cm^-3 / eV
    ks = np.sqrt(4 * np.pi * E2 * dndmu * 1e-24)                  # 1/A
    k = np.linspace(1e-4, 1.0, 4000)
    ex = np.empty_like(N)
    for i in range(len(N)):
        f = 1.0 / (1.0 + np.exp(np.clip(HB2M * k ** 2 / (M_DV * kT) - eta[i], -700, 700)))
        ex[i] = (2 / np.pi) * E2 * np.trapezoid(k ** 2 * f / (k ** 2 + ks[i] ** 2), k)
    # Coulomb hole with dynamic (single plasmon-pole) screening and carrier recoil, for each band edge:
    #   Sigma_c = -(e^2 / (pi eps)) int dq wp^2 / (w_q (w_q + e_q)),  w_q^2 = wp^2 (1 + q^2/ks^2) + e_q^2,  e_q = hbar^2 q^2 / 2m
    # (static limit e_q -> 0 gives the COHSEX -e^2 ks / (2 eps)). wp: electron plasma energy, conductivity mass 0.26.
    wp = np.sqrt(4 * np.pi * (n * 1e-24) * E2 * 2 * HB2M / 0.26)
    q = np.linspace(1e-5, 3.0, 6000)
    ch = np.zeros_like(N); ch_static = E2 * ks
    for i in range(len(N)):
        for m in (M_DV, M_H):
            eq = HB2M / m * q ** 2
            wq = np.sqrt(wp[i] ** 2 * (1 + q ** 2 / ks[i] ** 2) + eq ** 2)
            ch[i] += (E2 / np.pi) * np.trapezoid(wp[i] ** 2 / (wq * (wq + eq)), q)
    Nion = n * 1e-24                                              # ionized donors = free electrons (neutrality), 1/A^3
    imp_raw = sum(2 * np.pi * Nion * E2 ** 2 / ((HB2M / m) * ks ** 3) for m in (M_DV, M_H))
    imp = imp_raw / (1 + imp_raw / ch_static)                     # smooth cap at the (static) Coulomb-hole scale
    tot = ex + ch + imp
    if return_parts:
        return dict(total=tot, exchange=ex, coulomb_hole=ch, coulomb_hole_static=ch_static, impurity=imp, ks_invA=ks, eta=eta, wp_eV=wp)
    return tot


_BGN_CACHE = {}


def bgn_table(N, T=T_DEF):
    """bgn_manybody interpolated in log10 N (table of 161 points, 1e14-1e21 cm^-3, cached per temperature)."""
    if T not in _BGN_CACHE:
        lg = np.linspace(14, 21, 161)
        _BGN_CACHE[T] = (lg, bgn_manybody(10 ** lg, T))
    lg, tb = _BGN_CACHE[T]
    return np.interp(np.log10(np.asarray(N, float)), lg, tb)


def log_p0(model, z, T=T_DEF, **dop):
    N = doping(z, **dop)
    kT = KB * T
    if model == 'H0':
        return np.zeros_like(N)
    if model == 'H1':
        return -np.log(N)
    if model == 'H4':                           # Fermi-Dirac + many-body (true) band-gap narrowing, incomplete ionization
        eta, Nc = fermi_eta(N, T)
        return bgn_table(N, T) / kT - eta - np.log(Nc)
    bgn = bgn_slotboom(N) if model.startswith('H2') else bgn_delalamo(N)
    if model.endswith('fd'):                    # Fermi-Dirac: p0 = n_i^2 exp(dEg/kT) / (Nc exp(eta)) (holes still nondegenerate)
        eta, Nc = fermi_eta(N, T)
        return bgn / kT - eta - np.log(Nc)
    n = ionized(N, T)
    return bgn / kT - np.log(n)


def cce(model, z_grid=None, S_cm_s=1e5, T=T_DEF, z_end=None, C_auger=2.8e-31, **dop):
    """Collection probability phi(z') on z_grid (um). Finite-volume solve of the adjoint equation."""
    if z_grid is None:
        z_grid = np.linspace(0.0, 8.0, 1601)
    z = np.asarray(z_grid, float)
    N = doping(z, **dop)
    if z_end is None:                                   # depleted-bulk edge: where the doping falls to 1e15 cm^-3
        z_end = z[np.argmax(N < 1e15)] if np.any(N < 1e15) else z[-1]
    m = z <= z_end
    zz = z[m]; h = np.diff(zz)
    # free electrons for the Auger term, from the same statistics as the model's potential
    n = N[m] if model in ('H0', 'H1') else (free_electrons_fd(N[m], T) if (model == 'H4' or model.endswith('fd')) else ionized(N[m], T))
    D = mobility_p(N[m], T) * KB * T * 1e8               # um^2/s
    tau = lifetime_p(np.maximum(n, 1.0), N[m], C_auger)
    lp = log_p0(model, zz, T, **dop)
    lp = lp - lp.max()
    w = np.exp(lp) * D                                    # p0 D at nodes
    wf = 0.5 * (w[1:] + w[:-1]) / h                       # face conductances
    M = len(zz)
    A = np.zeros((3, M)); b = np.zeros(M)                 # banded: upper, diag, lower
    vol = np.empty(M); vol[1:-1] = 0.5 * (h[1:] + h[:-1]); vol[0] = 0.5 * h[0]; vol[-1] = 0.5 * h[-1]
    sink = np.exp(lp) / tau * vol
    diag = sink.copy()
    diag[:-1] += wf; diag[1:] += wf
    diag[0] += np.exp(lp[0]) * S_cm_s * 1e4               # surface recombination  (p0 S)
    A[1] = diag; A[0, 1:] = -wf; A[2, :-1] = -wf
    A[1, -1] = 1.0; A[2, -2] = 0.0; b[-1] = 1.0           # phi(L) = 1
    from scipy.linalg import solve_banded
    phi = np.ones_like(z)
    phi[m] = solve_banded((1, 1), A, b)
    return np.clip(phi, 0.0, 1.0)


def crossings(z, phi, levels=(0.1, 0.5, 0.9)):
    return [float(np.interp(l, phi, z)) if phi.min() < l < phi.max() else float('nan') for l in levels]
