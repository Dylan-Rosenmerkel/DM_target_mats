"""Dark holes made inside the absorber film itself (CuFeS2, gap 0.55 eV) and not at the contact: highest temperature for the dark goal, for a depleted and for an n-type film.

Defects in the middle of the gap, lifetime tau (Shockley-Read-Hall).
    depleted film (thickness d):   n_i / (2 tau) per volume over all of d; activation energy half the gap
    n-type film (N donors):        holes n_i^2 / (N tau) per volume; from within the diffusion length L or d they reach the contact; activation energy the whole gap
    n-type, layer emptied by the field F of the silicon:   w = eps F / (e N), as thin as one atomic plane at 1e18 per cm3, with n_i / (2 tau)
python scripts/film_budget.py     -> results/film_budget.md
"""
import os

import numpy as np
from scipy.optimize import brentq

KB, GOAL, AREA = 8.617e-5, 1.39e-5, 2.25e-6                    # eV/K; holes per pixel and day; cm2 (15 um pixel)
GAP, MC, MV, MU = 0.55, 1.40, 1.24, 5.0                        # eV; density-of-states masses (cufes2.py --stage mass; two valence tops of 0.78); hole mobility in cm2/Vs: poor film
MU_GOOD = 1000.                                                # a good crystal at 50 K (hole_range.py, upper value)
FIELD, EPS = 5e3, 11.7 * 8.854e-14


def ni(T, gap=GAP):
    return 2.51e19 * (MC * MV) ** .75 * (T / 300) ** 1.5 * np.exp(-gap / (2 * KB * T))


def depleted(T, d, tau, gap=GAP):
    """Holes per pixel and day from a depleted layer of thickness d (cm)."""
    return ni(T, gap) / (2 * tau) * d * AREA * 86400


def length(T, tau, mu=None):
    return np.sqrt((mu or MU) * KB * T * tau)


def ntype(T, d, tau, N, gap=GAP, mu=None):
    """The same from an n-type film: neutral part and the layer emptied by the field."""
    L = length(T, tau, mu); w = min(EPS * FIELD / 1.602e-19 / N, d)
    return ni(T, gap) ** 2 / N / tau * L * np.tanh(d / L) * AREA * 86400 + depleted(T, w, tau, gap)


def t_max(f, *a, **k):
    return brentq(lambda t: np.log(f(t, *a, **k) / GOAL), 15, 290)


def collected(d, T, tau, mu=None):
    """Share of holes, made evenly over the n-type film, that diffuse to the contact."""
    L = length(T, tau, mu); return L / d * np.tanh(d / L)


def trench(d, depth, pitch):
    """Film of thickness d (cm) on both walls of trenches: film volume per chip area (cm) and contact area per chip area."""
    return 2 * d * depth / pitch, 2 * depth / pitch


def trench_table(tau=1e-9, T=50.):
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import contact_capture as K
    out = ['| film on the walls (um) | trenches (um) | film per chip area (um) | holes collected at 50 K | collected film (um) | the same collected from a flat film of any thickness (um), at most | contact limit (step 0.50 eV, level 0.165 eV) |', '|---|---|---|---|---|---|---|']
    for d in (.05, .1, .2):
        for depth, pitch in ((20, 2), (50, 2)):
            t, a = trench(d * 1e-4, depth * 1e-4, pitch * 1e-4); c = collected(d * 1e-4, T, tau)
            out.append(f'| {d} | {depth} deep, every {pitch} | {t * 1e4:.1f} | {100 * c:.0f} % | {t * 1e4 * c:.2f} | {length(T, tau) * 1e4:.2f} | {K.t_max(.165, .50, goal=GOAL / a):.0f} K |')
    return '\n'.join(out) + '\n'


def table():
    out = ['| film (um) | hole lifetime | depleted film | n-type film, 1e18 donors per cm3 | holes collected at 50 K, poor film | good crystal |', '|---|---|---|---|---|---|']
    for d in (.2, 1., 5.):
        for tau, s in ((1e-10, '0.1 ns'), (1e-9, '1 ns'), (1e-8, '10 ns')):
            a = t_max(ntype, d * 1e-4, tau, 1e18, mu=MU_GOOD); c, e = (100 * collected(d * 1e-4, 50, tau, m) for m in (MU, MU_GOOD))
            out.append(f'| {d} | {s} | {t_max(depleted, d * 1e-4, tau):.0f} K | {a:.0f} K | {c:.0f} % | {e:.0f} % |')
    return '\n'.join(out) + '\n'


if __name__ == '__main__':
    t = f'# Dark current from inside a CuFeS2 film (scripts/film_budget.py)\n\nGoal {GOAL:.2e} holes per pixel and day, gap {GAP} eV, hole mobility {MU:.0f} cm2/Vs in a poor film (assumed) and {MU_GOOD:.0f} in a good crystal at 50 K (hole_range.py, upper value).\n\n' + table() + '\n## Film on the walls of trenches (poor film, lifetime 1 ns)\n\n' + trench_table()
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'film_budget.md'), 'w').write(t); print(t)
