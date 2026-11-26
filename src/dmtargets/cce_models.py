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
Material models: Arora hole mobility (T-dependent), Auger (C = 2.8e-31 cm^6/s) + SRH lifetime, P donor ionization energy
45 meV reduced as 1 / (1 + (N/3e18)^2) (Altermatt-like), Boltzmann statistics (degeneracy neglected).
Doping profile (SIMS-anchored, as in the user's physics model): plateau 3e20 cm^-3 to depth z_p, tail e-folding 0.47 um down to
3e19 cm^-3, then a flatter "kink-and-tail" e-folding lam2, on the 1.15e11 cm^-3 bulk. z_p, lam2 and S are calibrated so that H2
reproduces the user's 10/50/90 % points (1.7/3.1/4.0 um); H0, H1 and H3 then use the SAME doping and surface.
"""
from __future__ import annotations

import numpy as np

KB = 8.617333e-5           # eV/K
T_DEF = 135.0
N_BULK = 1.15e11


def doping(z, z_p=0.6, lam1=0.47, lam2=0.7, n_plat=3e20, n_kink=3e19):
    z = np.asarray(z, float)
    z_k = z_p + lam1 * np.log(n_plat / n_kink)
    N = np.where(z < z_p, n_plat, np.where(z < z_k, n_plat * np.exp(-(z - z_p) / lam1), n_kink * np.exp(-(z - z_k) / lam2)))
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


def lifetime_p(n, N):
    return 1.0 / (2.8e-31 * n ** 2 + (1 + N / 5e16) / 1e-5)


def fermi_eta(N, T=T_DEF):
    """Reduced Fermi level eta = (E_F - E_c)/kT from charge neutrality with Fermi-Dirac statistics and incomplete ionization:
    Nc F_1/2(eta) = N_D / (1 + 2 exp(eta + Ed/kT)).  F_1/2 via the Bednarczyk-Bednarczyk approximation (error < 0.4 %)."""
    N = np.asarray(N, float)
    Nc = 2.8e19 * (T / 300.0) ** 1.5; kT = KB * T
    Ed = 0.045 / (1 + (N / 3e18) ** 2)

    def F12(e):
        a = e ** 4 + 33.6 * e * (1 - 0.68 * np.exp(-0.17 * (e + 1) ** 2)) + 50
        return 1.0 / (np.exp(-e) + 3 * np.sqrt(np.pi) / 4 * a ** (-3 / 8))
    lo = np.full_like(N, -60.0); hi = np.full_like(N, 60.0)
    for _ in range(80):
        m = 0.5 * (lo + hi)
        f = Nc * F12(m) - N / (1 + 2 * np.exp(np.minimum(m + Ed / kT, 700)))
        lo = np.where(f < 0, m, lo); hi = np.where(f >= 0, m, hi)
    return 0.5 * (lo + hi), Nc


def log_p0(model, z, T=T_DEF, **dop):
    N = doping(z, **dop)
    kT = KB * T
    if model == 'H0':
        return np.zeros_like(N)
    if model == 'H1':
        return -np.log(N)
    bgn = bgn_slotboom(N) if model.startswith('H2') else bgn_delalamo(N)
    if model.endswith('fd'):                    # Fermi-Dirac: p0 = n_i^2 exp(dEg/kT) / (Nc exp(eta)) (holes still nondegenerate)
        eta, Nc = fermi_eta(N, T)
        return bgn / kT - eta - np.log(Nc)
    n = ionized(N, T)
    return bgn / kT - np.log(n)


def cce(model, z_grid=None, S_cm_s=1e5, T=T_DEF, z_end=None, **dop):
    """Collection probability phi(z') on z_grid (um). Finite-volume solve of the adjoint equation."""
    if z_grid is None:
        z_grid = np.linspace(0.0, 8.0, 1601)
    z = np.asarray(z_grid, float)
    N = doping(z, **dop)
    if z_end is None:                                   # depleted-bulk edge: where the doping falls to 1e15 cm^-3
        z_end = z[np.argmax(N < 1e15)] if np.any(N < 1e15) else z[-1]
    m = z <= z_end
    zz = z[m]; h = np.diff(zz)
    n = N[m] if model in ('H0', 'H1') else ionized(N[m], T)   # (lifetime only; Auger uses the free-electron density)
    D = mobility_p(N[m], T) * KB * T * 1e8               # um^2/s
    tau = lifetime_p(np.maximum(n, 1.0), N[m])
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
