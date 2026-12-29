"""Positive charge at the misfit defects of a relaxed InAs film: how much can the hole contact stand?

Measured on InAs/GaP(001): ~1e13 ionised donors per cm2 at the crossings of the misfit dislocations, still ionised at 5 K (abstracts, see README). The film screens them with an electron
layer; its bands bend down at the contact and holes meet a hill. Hill: Thomas-Fermi electrons at T = 0 with the non-parabolic InAs band,
    (e^2 / eps) N^2 / 2 = integral of n(E) dE from 0 to the hill height.
Passage of a hole at the foot of the hill: tunnelling (light or heavy hole, WKB) or over the top at the temperature T, tried v / (2 x hill width) times per second.
It must win against recombination in the electron layer: Auger C n^2 + radiative B n (n: mean density).
python scripts/misfit_charge.py    -> results/misfit_charge.md"""
import os

import numpy as np
from scipy.optimize import brentq

H2M, E2, KB, EPS, EG, MC = 3.80998, 14.39964, 8.617e-5, 15.1, 0.415, 0.023        # eV A2; eV A; eV/K; InAs
MLH, MHH = .026, .41; AUGER, BRAD = 2e-27, 1e-10                                 # masses; cm6/s; cm3/s (rough, both rise or stay on cooling)


def density(E):
    """Electrons per A3 with the Fermi level E (eV) above the band edge."""
    E = np.maximum(E, 0); return (MC * E * (1 + E / EG) / H2M) ** 1.5 / (3 * np.pi ** 2)


def charge(E0):
    """Donors per cm2 screened by a hill of height E0 (eV)."""
    e = np.linspace(0, E0, 2001); return 1e16 * np.sqrt(2 * EPS / (4 * np.pi * E2) * np.trapezoid(density(e), e))


def hill(N):
    return brentq(lambda x: charge(x) - N, 1e-5, 3)


def profile(E0, lowest=.003):
    """Distance (A) from the contact and height of the hill, down to `lowest` eV: dE/dz = 4 pi e^2 N(E) / eps."""
    e = np.geomspace(lowest, E0, 600); f = 4 * np.pi * E2 / EPS * np.array([charge(x) for x in e]) * 1e-16
    z = np.concatenate([[0], np.cumsum(.5 * (1 / f[1:] + 1 / f[:-1]) * np.diff(e))]); return z[-1] - z, e


def passage(N, T, m):
    """Chance per try, best energy between the foot and the top of the hill: tunnelling times the Boltzmann factor to get there."""
    E0 = hill(N); z, e = profile(E0); best = 0
    for x in np.linspace(0, E0, 80):
        k = np.sqrt(m * np.clip(e - x, 0, None) / H2M); best = max(best, np.exp(-2 * abs(np.trapezoid(k, z)) - x / KB / T))
    return best


def odds(N, T):
    """Share of holes that pass, and the hill height, its width at a tenth of its height (nm)."""
    E0 = hill(N); z, e = profile(E0); w = z[np.argmin(abs(e - .1 * E0))]; n = N / (w * 1e-8)
    go = max(passage(N, T, m) * 5.93e7 * np.sqrt(KB * T / m) / (2 * w * 1e-8) for m in (MLH, MHH)); lose = AUGER * n ** 2 + BRAD * n
    return go / (go + lose), E0, w / 10


def table(T=37.):
    out = ['| uncompensated donors per cm2 | hill for holes (eV) | width (nm) | holes that pass at %.0f K | at 80 K |' % T, '|---|---|---|---|---|']
    for N in (1e13, 3e12, 1e12, 5e11, 3e11, 1e11, 3e10):
        a, b = odds(N, T), odds(N, 80.); out.append('| %.0e | %.2f | %.0f | %s | %s |' % (N, a[1], a[2], *('%.0f %%' % (100 * x[0]) if x[0] > .005 else '%.0e' % x[0] for x in (a, b))))
    return '\n'.join(out) + '\n'


def crossings(mismatch, a=5.431):
    """Dislocation crossings per cm2 for a square grid of 90-degree dislocations."""
    return 1e16 * (mismatch * np.sqrt(2) / a) ** 2


if __name__ == '__main__':
    t = '# Charge of the misfit defects at an InAs contact (scripts/misfit_charge.py)\n\n' + table()
    t += '\nField of the silicon (5 kV/cm) balances %.1e charges per cm2; below that the film stays free of electrons.\n' % (EPS * 5e3 / (4 * np.pi * E2 * 1e-8) * 1e0)
    t += '\nCrossings of 90-degree dislocations per cm2: ' + ', '.join('%s %.1e' % (n, crossings(m)) for n, m in (('InAs (11.6 %)', .116), ('CuFeS2 (2.6 %)', .026), ('CuFeS2 with 20 % Se (1.7 %)', .017))) + '\n'
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'misfit_charge.md'), 'w').write(t); print(t)
