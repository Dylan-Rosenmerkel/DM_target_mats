"""Electron trajectories in silicon: Joy's single-scattering Monte Carlo (electron-microscopy standard; D. C. Joy, "Monte Carlo
Modeling for Electron Microscopy and Microanalysis", OUP 1995). Used for keV electrons from back-surface 210Pb (dmtargets / PCC).

Elastic scattering: screened Rutherford cross section with Bishop's screening parameter
    alpha = 3.4e-3 Z^0.67 / E,        sigma_el = 5.21e-21 Z^2 / E^2 * 4 pi / (alpha (1 + alpha)) * ((E + 511)/(E + 1022))^2   [cm^2],
E in keV. Mean free path lambda = A / (N_A rho sigma). Step s = -lambda ln(u). Polar angle: cos(theta) = 1 - 2 alpha u / (1 + alpha - u).
Energy loss along the step: Joy-Luo modified Bethe stopping power
    dE/ds = -7.85e4 (Z rho / (A E)) ln(1.166 (E + 0.85 J) / J)   [keV/cm],   J = (9.76 Z + 58.5 Z^-0.19) eV,
valid down to ~J. Electrons are followed down to E_cut (default 0.1 keV); the rest is deposited at the end point.
Geometry: semi-infinite Si, z' = depth below the surface (z' < 0 = outside: the electron is gone, a backscatter if it started inside
pointing out, or crossed back). Validation: backscatter coefficient for normal incidence on Si (measured ~0.16-0.19 at 5-30 keV).
"""
from __future__ import annotations

import numpy as np

Z, A, RHO = 14.0, 28.0855, 2.329
J_KEV = (9.76 * Z + 58.5 * Z ** -0.19) * 1e-3
NA = 6.02214076e23


def alpha(E):
    return 3.4e-3 * Z ** 0.67 / E


def sigma_el(E):
    a = alpha(E)
    return 5.21e-21 * Z ** 2 / E ** 2 * 4 * np.pi / (a * (1 + a)) * ((E + 511.0) / (E + 1022.0)) ** 2


def mfp_um(E):
    return A / (NA * RHO * sigma_el(E)) * 1e4


def dEds_keV_per_um(E):
    return 7.85e4 * (Z * RHO / (A * E)) * np.log(np.maximum(1.166 * (E + 0.85 * J_KEV) / J_KEV, 1.0001)) * 1e-4


def track(E0, z0, mu0, rng, E_cut=0.1, max_steps=200000, t_dead=0.0):
    """One electron: start energy E0 (keV), depth z0 (um), direction cosine mu0 w.r.t. +z' (into the bulk).
    t_dead > 0: a dead (non-collecting) layer of the same stopping power occupies -t_dead < z' < 0 (the backside coating stack); the
    electron escapes only below -t_dead. Deposits at z' < 0 are returned with their negative depth (callers give them eta = 0).
    Returns (depths of the step midpoints, energy deposited per step in eV, escaped: bool)."""
    E, z = E0, z0
    w = mu0; phi_dir = rng.uniform(0, 2 * np.pi)
    d = np.array([np.sqrt(max(0.0, 1 - w * w)) * np.cos(phi_dir), np.sqrt(max(0.0, 1 - w * w)) * np.sin(phi_dir), w])
    zs, es = [], []
    for _ in range(max_steps):
        if E <= E_cut:
            zs.append(z); es.append(E * 1000.0)
            return np.array(zs), np.array(es), False
        s = -mfp_um(E) * np.log(rng.random())
        dE = min(dEds_keV_per_um(E) * s, E)
        z_new = z + d[2] * s
        if z_new < -t_dead:                                 # leaves through the outer surface: deposit the fraction of the step inside
            f = (z + t_dead) / max(z - z_new, 1e-30)
            zs.append(0.5 * (z - t_dead)); es.append(dE * f * 1000.0)
            return np.array(zs), np.array(es), True
        zs.append(0.5 * (z + z_new)); es.append(dE * 1000.0)
        z = z_new; E -= dE
        # elastic deflection
        a = alpha(E); u = rng.random()
        ct = 1 - 2 * a * u / (1 + a - u); st = np.sqrt(max(0.0, 1 - ct * ct)); ph = rng.uniform(0, 2 * np.pi)
        # rotate direction d by (theta, phi)
        if abs(d[2]) > 0.99999:
            d = np.array([st * np.cos(ph), st * np.sin(ph), ct * np.sign(d[2])])
        else:
            sq = np.sqrt(1 - d[2] ** 2)
            dx = st * (d[0] * d[2] * np.cos(ph) - d[1] * np.sin(ph)) / sq + d[0] * ct
            dy = st * (d[1] * d[2] * np.cos(ph) + d[0] * np.sin(ph)) / sq + d[1] * ct
            dz = -st * np.cos(ph) * sq + d[2] * ct
            d = np.array([dx, dy, dz]); d /= np.linalg.norm(d)
    return np.array(zs), np.array(es), False


def backscatter_coefficient(E0, n=2000, seed=1):
    rng = np.random.default_rng(seed)
    return float(np.mean([track(E0, 0.0, 1.0, rng)[2] for _ in range(n)]))
