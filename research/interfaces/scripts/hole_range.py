"""How far holes get in a good CuFeS2 crystal: mobility from the calculated hole mass (cufes2.py --stage mass) instead of an assumed value.

Three things stop a hole at 50 K: sound waves of the crystal (deformation potential), charged donors, neutral donors (electrons frozen on them). Optical phonons are frozen out.
Charged donors: screened Coulomb repulsion, exact phase shifts (not the Born formula, which fails for heavy slow holes). Neutral donors: Erginsoy. Grain boundaries and other
defects are not included, so this is an upper value for a real film.
python scripts/hole_range.py     -> results/hole_range.md
"""
import json
import os

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn, spherical_yn

HERE = os.path.dirname(os.path.abspath(__file__)); H2M, E2, KB = 3.80998, 14.39964, 8.617333e-5     # eV A2; eV A; eV/K
C11, EPS = 1.2e11, 15.                                                                             # Pa (stiffness), static dielectric constant: both rough
E1 = 7.                                                                                            # eV, deformation potential (2-8 eV is usual for valence bands)


def masses():
    m = json.load(open(os.path.join(HERE, '..', 'results', 'dft_cufes2.json')))['mass']
    return 3 / sum(1 / -x for x in m['hole']['mass']), float(np.prod(m['electron']['mass'])) ** (1 / 3)     # conductivity mass; density-of-states mass


def rate_sound(E, m, T, e1=E1):
    """Scattering rate (1/s) at the energy E (eV): m kT E1^2 k / (pi hbar^3 C)."""
    hb, me, q = 1.0545718e-34, 9.10938e-31, 1.602177e-19; k = np.sqrt(E * m / H2M) * 1e10
    return m * me * KB * T * q * (e1 * q) ** 2 * k / (np.pi * hb ** 3 * C11)


def phases(k, m, lam, sign=1, eps=EPS):
    """Phase shifts of sign * E2 / (eps r) exp(-r / lam) for a particle of mass m; variable-phase equation."""
    g = sign * E2 / eps * m / H2M; out = []
    for l in range(int(k * lam * 4) + 4):
        f = lambda r, d: -g * np.exp(-r / lam) / r / k * ((k * r) * (np.cos(d) * spherical_jn(l, k * r) - np.sin(d) * spherical_yn(l, k * r))) ** 2
        out.append(solve_ivp(f, (1e-3, 25 * lam), [0.], rtol=1e-6, atol=1e-8).y[0, -1])
    return np.array(out)


def transport_section(k, m, lam, **kw):
    d = phases(k, m, lam, **kw); l = np.arange(len(d) - 1); return 4 * np.pi / k ** 2 * np.sum((l + 1) * np.sin(d[:-1] - d[1:]) ** 2)       # A2


def velocity(E, m):
    return 5.93097e7 * np.sqrt(E / m)                                                              # cm/s


def rate_charged(E, m, me, T, N, eps=EPS):
    kF = (3 * np.pi ** 2 * N * 1e-24) ** (1 / 3); EF = H2M * kF ** 2 / me                           # screening by as many electrons as donors
    lam = np.sqrt(eps * np.hypot(KB * T, 2 / 3 * EF) / (4 * np.pi * E2 * N * 1e-24)); return N * velocity(E, m) * transport_section(np.sqrt(E * m / H2M), m, lam, eps=eps) * 1e-16


def rate_neutral(E, m, me, N, eps=EPS):
    return N * velocity(E, m) * 20 * .529177 * eps / me / np.sqrt(E * m / H2M) * 1e-16               # section 20 a_B / k


def mobility(T, N, charged, e1=E1, eps=EPS):
    """cm2/Vs, Boltzmann average of the scattering time."""
    m, me = masses(); x = np.linspace(.1, 8, 14); E = x * KB * T
    r = np.array([rate_sound(e, m, T, e1) + (rate_charged(e, m, me, T, N, eps) if charged else rate_neutral(e, m, me, N, eps)) for e in E])
    w = x ** 1.5 * np.exp(-x); return 1.75882e15 / m * np.sum(w / r) / np.sum(w)


def table(T=50.):
    out = ['| donors per cm3 | mobility, donors charged | mobility, donors neutral | range at 1 ns | range at 10 ns |', '|---|---|---|---|---|']
    for N in (1e17, 1e18, 1e19):
        a, b = mobility(T, N, True), mobility(T, N, False); L = [[np.sqrt(u * KB * T * t) * 1e4 for u in (a, b)] for t in (1e-9, 1e-8)]
        out.append(f'| {N:.0e} | {a:.0f} | {b:.0f} | {min(L[0]):.2f} - {max(L[0]):.2f} um | {min(L[1]):.2f} - {max(L[1]):.2f} um |')
    return '\n'.join(out) + '\n'


if __name__ == '__main__':
    m, me = masses()
    t = f'# Range of holes in CuFeS2 at 50 K (scripts/hole_range.py)\n\nHole mass {m:.2f}, electron mass (density of states) {me:.2f}, PBE+U. Mobility in cm2/Vs; upper values (no grain boundaries).\n\n' + table()
    t += '\nSpread at 1e18: ' + ', '.join(f'{n} {mobility(50., 1e18, True, **k):.0f} / {mobility(50., 1e18, False, **k):.0f}' for n, k in {'deformation potential 4 eV': dict(e1=4.), '10 eV': dict(e1=10.), 'dielectric constant 10': dict(eps=10.), '25': dict(eps=25.)}.items()) + '\n'
    open(os.path.join(HERE, '..', 'results', 'hole_range.md'), 'w').write(t); print(t)
