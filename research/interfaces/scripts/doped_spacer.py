"""A doped GaP spacer that lifts CuFeS2 against Si(100) without a hole pocket: donor sheet at the silicon side, acceptor sheet at the CuFeS2 side.

Energies against Ev(Si), eV. GaP on a contact without a dipole: EV_GAP (PBE -0.31, HSE06 -0.07 more). The sheets drop V over the spacer d:
    Ev(GaP) at the film side = EV_GAP + V      (top of the hole pocket at the acceptors; no trap while it stays below 0)
    Ev(film) = EV_GAP + V + FILM_GAP,  Ec(film) = Ev(film) + GAP
    sheet density N = eps V / (4 pi e^2 ...) = V / (4 pi E2 d)
Holes: transmission of the triangular barrier (transfer matrix), times the rate at which a hole held at the film side by the field F hits it.
Random dopants: ions of both sheets at independent random places; standard deviation of the potential at the film side, averaged over the size S of a carrier,
for wavelengths up to LMAX (it grows with the square root of ln LMAX).   sigma^2 = int d2q/(2 pi)^2 (2 pi E2/q)^2 N (exp(-2 q z1) + exp(-2 q z2)) exp(-q^2 S^2)
    python scripts/doped_spacer.py          -> results/doped_spacer.md
"""
import os

import numpy as np

H2M, HBAR = 3.80998, 6.5821e-16                                 # hbar^2/2m0 (eV A^2), eV s
E2 = 14.39964 / 11.1                                            # e^2/(4 pi eps0 eps) in GaP, eV A
EV_GAP, FILM_GAP, GAP = -0.38, 0.19 - 0.24 + 0.07, 0.55         # HSE06 on all three materials; FILM_GAP: S/P contact (dft/cufes2.py, c001)
MH, F, S, LMAX = 0.33, 5e-5, 15.0, 1000.0                       # heavy hole of GaP along [001]; 5 kV/cm in eV/A; carrier size and longest wavelength (A)


def sheet(V, d):
    """Ions per cm2 in each sheet for a drop of V (eV) over d (A)."""
    return V / (4 * np.pi * E2 * d) * 1e16


def transmission(e, d, V, m=MH, n=400):
    """Hole of energy e (eV above its edge in the film) through GaP; all layers with mass m. Hole barrier: FILM_GAP at the film side, FILM_GAP + V at the silicon side."""
    z = (np.arange(n) + .5) * d / n; U = FILM_GAP + V * z / d; end = FILM_GAP + V + EV_GAP                         # silicon's edge on the hole scale of the film
    k = np.sqrt((e - np.concatenate([[0], U, [end]])).astype(complex) * m / H2M); M = np.eye(2, dtype=complex); h = d / n
    for j in range(n + 1):
        r = k[j + 1] / k[j]; p = np.exp(1j * k[j + 1] * h) if j < n else 1.0
        M = M @ (0.5 * np.array([[1 + r, 1 - r], [1 - r, 1 + r]])) @ np.array([[1 / p, 0], [0, p]])
    return float((k[-1].real / k[0].real) / abs(M[0, 0]) ** 2)


def escape(d, V, m=MH):
    """Mean time (s) for a hole held at the film side by the field F to pass the spacer: lowest level of the triangular well, classical bounce rate."""
    e = 2.338 * (H2M / m) ** (1 / 3) * F ** (2 / 3); nu = F / (2 * HBAR * np.sqrt(e * m / H2M))
    return 1 / (nu * transmission(e, d, V, m))


def roughness(N, d, z=5.0, s=S, lmax=LMAX):
    """Standard deviation (eV) of the potential at a distance z behind the acceptor sheet; N ions per cm2 in each sheet, sheets d apart."""
    q = np.geomspace(2 * np.pi / lmax, 10 / s, 4000); f = 2 * np.pi * E2 ** 2 * N * 1e-16 / q * (np.exp(-2 * q * z) + np.exp(-2 * q * (z + d))) * np.exp(-(q * s) ** 2)
    return float(np.sqrt(np.trapezoid(f, q)))


def table(V=0.31):
    ev = EV_GAP + V + FILM_GAP
    out = [f'Drop {V:.2f} eV: Ev(film) = {ev:+.2f}, Ec(film) = {ev + GAP:.2f}, top of the pocket {EV_GAP + V:+.2f} eV (against Ev(Si)).\n',
           '| spacer (nm) | ions per cm2 in each sheet | hole escape time (s) | random dopants: step varies by (eV, 1 sigma) |', '|---|---|---|---|']
    for d in (5, 10, 15, 20, 30, 40):
        N = sheet(V, d); out.append(f'| {d / 10:.1f} | {N:.1e} | {escape(d, V):.0e} | {roughness(N, d):.2f} |')
    return '\n'.join(out) + '\n'


if __name__ == '__main__':
    t = '# Doped GaP spacer between Si(100) and CuFeS2 (scripts/doped_spacer.py)\n\n' + table()
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'doped_spacer.md'), 'w').write(t); print(t)
