"""Thin Ge wells in Si(001), doped with boron, as a quantum-well detector (QWIP): signal, temperature and recapture of one well.

One heavy-hole band along the growth axis (mass MZ), parabolic in the plane (MP). The depth of the square well is fitted to the
isolated-well barrier from DFT (dft/sige_well.py). The holes sit in the well with their acceptors, so the layer is neutral.
    level  phi_level(p): bound level below the Si valence-band edge, with the Hartree potential of the doped layer
    fill   pi hbar^2 p / MP: the holes fill the level up to E_F; thermal emission starts from there: phi_th = phi_level - fill (+ exchange)
    signal bound -> continuum with E along the growth axis; sum rule  int (2 MZ/hbar^2) w |z|^2 = 1 per hole
    recapture of a passing hole by emission of an optical phonon (deformation potential DK, 63 meV):
           s = DK^2 MP g / (2 rho w hbar^2),  g = |psi_k|^2 at the well relative to a plane wave;   p_c = s / drift velocity
Units: A, eV, holes per cm2 where stated.
"""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

H2M = 3.80998                                                     # hbar^2/2m0, eV A^2
E2 = 14.39964 / 11.7                                              # e^2/(4 pi eps0 eps), eV A
MZ, MP, D_ML = 0.277, 0.25, 1.3675
ALPHA = 1 / 137.036


def grid(L=1600.0, dz=0.4):
    return np.arange(-L / 2, L / 2 + dz / 2, dz)


def solve(z, U, k=None):
    """Eigenstates of -H2M/MZ d2/dz2 - U (U > 0 binds). Returns energies (eV, bound < 0) and normalised states."""
    d = z[1] - z[0]; t = H2M / MZ / d**2
    kw = {} if k is None else dict(select='i', select_range=(0, k - 1))
    e, v = eigh_tridiagonal(2 * t - U, np.full(len(z) - 1, -t), **kw)
    return e, v / np.sqrt(d)


def select(z, U, lo, hi):
    d = z[1] - z[0]; t = H2M / MZ / d**2
    e, v = eigh_tridiagonal(2 * t - U, np.full(len(z) - 1, -t), select='v', select_range=(lo, hi))
    return e, v / np.sqrt(d)


def box(z, w):
    """Square well of width w, smoothed over one grid cell so that its area is exact."""
    d = z[1] - z[0]
    return np.clip((w / 2 - np.abs(z)) / d + 0.5, 0, 1)


def depth(phi, w, z):
    return brentq(lambda V: solve(z, V * box(z, w), 1)[0][0] + phi, 0.5 * phi, 6.0, xtol=1e-6)


def hartree(z, rho, p_cm2, w):
    """Potential energy gain (eV) of a hole from the acceptors in the well (-) and the hole cloud rho (+), p per cm2."""
    d = z[1] - z[0]; p = p_cm2 * 1e-16
    b = box(z, w); q = p * (rho - b / (b.sum() * d))              # net positive charge, 1/A3
    E = np.cumsum(q) * d
    U = -4 * np.pi * E2 * np.cumsum(E) * d                        # phi'' = -4 pi e q / eps
    return -(U - U[0])                                            # energy gain = -potential energy


def fill(p_cm2):
    return 2 * np.pi * H2M / MP * p_cm2 * 1e-16


def exchange_kF(p_cm2, rho, z):
    """Exchange energy (eV) of a hole at the Fermi level, with the finite thickness of the cloud."""
    kF = np.sqrt(2 * np.pi * p_cm2 * 1e-16); s = slice(None, None, 5); zz, r = z[s], rho[s] * (z[1] - z[0]) * 5
    k = np.abs(zz) < 120; zz, r = zz[k], r[k]
    dz = np.abs(zz[:, None] - zz[None])
    q = np.linspace(1e-4, 2 * kF, 120)                            # circle of radius kF through its own rim: angle 2 acos(q/2kF)
    f = np.array([r @ np.exp(-a * dz) @ r for a in q])
    return E2 / (2 * np.pi) * np.trapezoid(f * 2 * np.arccos(np.clip(q / (2 * kF), 0, 1)), q)


def doped(phi0, w, p_cm2, z=None):
    """Self-consistent (Hartree) level of the doped well. Returns dict(level, fill, exchange, U, psi)."""
    z = grid() if z is None else z
    V = depth(phi0, w, z) * box(z, w)
    U = V.copy()
    for _ in range(60):
        e, v = solve(z, U, 1); rho = v[:, 0] ** 2
        Un = V + hartree(z, rho, p_cm2, w)
        if np.abs(Un - U).max() < 1e-5:
            break
        U = 0.5 * U + 0.5 * Un
    return dict(level=-e[0], fill=fill(p_cm2), exchange=exchange_kF(p_cm2, rho, z), U=U, psi=v[:, 0], z=z)


def dipole(z, U, omega):
    """Oscillator strength per hole and eV for a field along z, on omega: each continuum state of the box, spread over the distance to
    its neighbours of the same parity. Also returns the strength summed over the states up to max(omega)."""
    d = z[1] - z[0]
    e, v = select(z, U, -5.0, omega.max() + 0.1)
    w = e - e[0]; f = MZ / H2M * w * ((v[:, 0] * z) @ v * d) ** 2
    w, f = w[1::2], f[1::2]                                       # the ground state is even, so only odd states count
    y = np.interp(omega, w[1:-1], f[1:-1] / (0.5 * (w[2:] - w[:-2])), left=0)
    return np.where(omega > -e[0], y, 0), f.sum()


def cross_section(dfdw, n=np.sqrt(11.7)):
    """cm2 per hole for light polarised along z in silicon: 2 pi^2 alpha hbar^2/(n MZ m0) df/dw."""
    return 4 * np.pi**2 * ALPHA * H2M / (n * MZ) * dfdw * 1e-16


def recapture(z, U, eps=0.02, v_cm_s=5e6, DK=6e8, hw=0.063):
    """Probability that a hole of kinetic energy eps (eV) is caught by the well while it passes at v_cm_s (one optical phonon)."""
    e, v = select(z, U, -5.0, 2 * eps + 0.01); k = np.argsort(np.abs(e - eps))[:8]   # average over a few box states of both parities
    if eps - e[0] < hw:
        return 0.0, 0.0
    L = z[-1] - z[0]; g = L * np.mean([(v[:, 0] ** 2 * v[:, j] ** 2).sum() * (z[1] - z[0]) for j in k])
    D, m, w = DK * 100 * 1.602e-19, MP * 9.109e-31, hw * 1.602e-19 / 1.0546e-34
    s = D**2 * m * g / (2 * 2329.0 * w * 1.0546e-34**2) * 100      # cm/s
    return s / v_cm_s, g
