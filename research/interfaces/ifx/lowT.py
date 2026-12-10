"""Low-temperature physics for the absorber -> Si hole route: dark current, abrupt-offset tunnelling, tunnel oxides.

Basic picture
-------------
* Dark current. A narrow-gap absorber generates thermal electron-hole pairs at a rate set by n_i^2 = Nc Nv exp(-Eg/kT).
  Any stack that collects a signal hole collects a thermal one just as well (both are thermalised within ps), so the
  absorber's thermal generation times the collection efficiency is the dark current. Interface engineering cannot remove
  it; only temperature (or a wider gap) can. Minority-carrier generation in an n-type absorber of thickness t:
      G = n_i^2 / (N_D tau)   ->   dark flux = G t   (e / cm^2 / s, collected with CCE ~ 1)
* Abrupt offsets. Doping sheets (planar-doped dipoles, Capasso-type) bend bands but cannot remove a band discontinuity:
  a step phi with a field E in front of it becomes a triangular barrier of width phi/(qE). Its WKB transmission
      T = exp(-4 sqrt(2 m) phi^(3/2) / (3 q hbar E))
  reaches ~1/e only at fields ~1e7 V/cm for phi = 0.6 eV, far above Si breakdown (~3e5 V/cm). So abrupt steps must be
  small (<~ a few kT at the operating T) and the rest of the alignment has to come from compositional grading.
* Tunnel oxides (wafer bonding). A thin amorphous oxide of height phi_b and thickness d passes a carrier with
      P = exp(-2 d sqrt(2 m_ox phi_b) / hbar)
  per attempt; it is lattice-free, so a bonded, defect-poor absorber can sit on an aligned template through it.
"""
from __future__ import annotations

import math

KB = 8.617333262e-5          # eV/K
HBAR = 1.054571817e-34
ME = 9.1093837e-31
Q = 1.602176634e-19


def nc(mass, T):
    """Effective density of states (cm^-3)."""
    return 2.509e19 * mass ** 1.5 * (T / 300.0) ** 1.5


def ni2(Eg, me, mh, T):
    return nc(me, T) * nc(mh, T) * math.exp(-max(Eg, 0.0) / (KB * T))


def dark_flux(Eg, me, mh, T, N_D=1e17, tau=1e-6, t_um=1.0):
    """Collected thermal generation (e / cm^2 / s) from a layer of thickness t (minority generation in a doped layer; for
    an intrinsic or semimetallic layer, N_D -> max(N_D, n_i))."""
    n2 = ni2(Eg, me, mh, T)
    N = max(N_D, math.sqrt(n2))
    return n2 / (N * tau) * t_um * 1e-4


def per_pixel_day(flux, pix_um=15.0):
    return flux * (pix_um * 1e-4) ** 2 * 86400.0


def T_max(Eg, me, mh, target_e_pix_day=1e-3, lo=0.3, hi=300.0, **kw):
    """Highest temperature at which the layer's dark current stays below the target (bisection in log T)."""
    f = lambda T: per_pixel_day(dark_flux(Eg, me, mh, T, **kw)) - target_e_pix_day   # noqa: E731
    if f(lo) > 0:
        return lo
    if f(hi) < 0:
        return hi
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    return lo


def triangular_transmission(phi, E_Vcm, mass):
    """WKB (Fowler-Nordheim) transmission through a triangular barrier of height phi (eV) in a field E (V/cm)."""
    if phi <= 0:
        return 1.0
    E = E_Vcm * 100.0
    expo = 4.0 * math.sqrt(2.0 * mass * ME) * (phi * Q) ** 1.5 / (3.0 * Q * HBAR * E)
    return math.exp(-expo)


def field_for_transparency(phi, mass, target=1 / math.e):
    """Field (V/cm) at which a triangular barrier of height phi transmits `target`."""
    expo = -math.log(target)
    E = 4.0 * math.sqrt(2.0 * mass * ME) * (phi * Q) ** 1.5 / (3.0 * Q * HBAR * expo)
    return E / 100.0


def oxide_transmission(phi_b, d_nm, m_ox):
    """Direct-tunnelling probability through a rectangular barrier (WKB), height phi_b (eV), thickness d (nm)."""
    kappa = math.sqrt(2.0 * m_ox * ME * phi_b * Q) / HBAR
    return math.exp(-2.0 * kappa * d_nm * 1e-9)


def capasso_max_step(sigma_cm2, d_nm, eps):
    """Potential step (V) from a planar-doped dipole: two sheets +-sigma a distance d apart (depleted). The field between
    them is q sigma / eps."""
    E = Q * sigma_cm2 * 1e4 / (eps * 8.8541878128e-12)          # V/m
    return E * d_nm * 1e-9, E / 100.0


def phi_min(T, target_e_pix_day=1e-3, pix_um=15.0, mass=0.3):
    """Smallest thermionic barrier (eV) that keeps the emission from a carrier reservoir (metal, semimetal, or degenerate
    absorber) below the dark-current target: J/q = A* T^2 exp(-phi/kT) with A* = 120 m* A cm^-2 K^-2."""
    J = target_e_pix_day / ((pix_um * 1e-4) ** 2 * 86400.0)
    AT2 = 120.0 * mass * T * T / Q
    return KB * T * math.log(AT2 / J)


def fowler_yield(E, phi, C=1.0):
    """Internal-photoemission yield per absorbed photon (Fowler): Y = C (E - phi)^2 / E for E > phi. Typical C for silicide/Si
    Schottky detectors is ~0.1-0.3 eV^-1 (PtSi). sqrt(Y E) is linear in E and crosses zero at phi: the barrier measurement."""
    return C * (E - phi) ** 2 / E if E > phi else 0.0
