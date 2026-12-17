"""Dark current of a Ge absorber fed through a graded SiGe layer into a p-channel Skipper CCD, versus temperature.

Why: the grade only collects holes if it carries a field (results/group4_grade.md), i.e. if it is depleted. A depleted layer
generates n_i / (2 tau) per volume (Shockley-Read-Hall, midgap traps), against n_i^2 / (N_D tau) for a quasi-neutral doped
layer (ifx/lowT.dark_flux). At 135 K n_i(Ge) ~ 1e5 cm^-3 against n_i(Si) ~ 1e-3 cm^-3, so the Ge-rich end of a depleted grade
dominates everything.

Layers (15 um pixels, e/pix/day):
  - Si bulk, 675 um depleted (sanity anchor: SENSEI/DAMIC-M Skippers measure ~1e-4 e/pix/day near 135 K);
  - Ge absorber, quasi-neutral, n-type 1e17, 1 um (diffusion only: the earlier T_max estimate);
  - linear Si(1-x)Ge(x) grade x = 1 -> 0 over L, fully depleted (the field the grade needs).
Gap: Weber & Alonso, PRB 40, 5683 (1989) (4.2 K; Delta- and L-like branches), shifted to T by interpolating the Si and Ge
Varshni shifts. DOS masses interpolated linearly. Output: results/dark_grade.md, figures/dark_grade.{png,pdf}.
"""
import os
import sys
import math

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import ifx.lowT as lt   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results')
FIG = os.path.join(HERE, '..', 'figures')
PIX_CM2 = (15e-4) ** 2
TARGET = 1e-3          # e/pix/day, the budget used throughout (lowT)


def varshni(Eg0, a, b, T):
    return Eg0 - a * T * T / (T + b)


def eg_sige(x, T):
    """Relaxed Si(1-x)Ge(x) gap (eV) at temperature T."""
    eg4 = min(1.155 - 0.43 * x + 0.206 * x * x, 2.010 - 1.270 * x)
    dsi = varshni(1.170, 4.73e-4, 636.0, T) - varshni(1.170, 4.73e-4, 636.0, 4.2)
    dge = varshni(0.7437, 4.774e-4, 235.0, T) - varshni(0.7437, 4.774e-4, 235.0, 4.2)
    return eg4 + (1 - x) * dsi + x * dge


def ni(x, T):
    me = 1.08 * (1 - x) + 0.56 * x
    mh = 0.81 * (1 - x) + 0.29 * x
    return math.sqrt(lt.ni2(eg_sige(x, T), me, mh, T))


def per_day(flux_cm2_s):
    return flux_cm2_s * PIX_CM2 * 86400.0


def si_bulk(T, tau=10e-3, d_um=675.0):
    return per_day(ni(0.0, T) / (2 * tau) * d_um * 1e-4)


def ge_quasi_neutral(T, t_um=1.0, N_D=1e17, tau=1e-6):
    return per_day(lt.dark_flux(eg_sige(1.0, T), 0.56, 0.29, T, N_D=N_D, tau=tau, t_um=t_um))


def grade_depleted(T, L_um=3.0, tau=1e-6, n=4000):
    z = np.linspace(0.0, 1.0, n)                          # x = 1 - z along the grade
    g = np.array([ni(1.0 - zz, T) for zz in z]) / (2 * tau)
    return per_day(np.trapezoid(g, z) * L_um * 1e-4)


def t_max(f):
    lo, hi = 20.0, 300.0
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        lo, hi = (mid, hi) if f(mid) < TARGET else (lo, mid)
    return lo


def main():
    cases = [
        ('Si bulk 675 um depleted, tau_g 10 ms', lambda T: si_bulk(T)),
        ('Ge absorber 1 um, quasi-neutral n 1e17, tau 1 us', lambda T: ge_quasi_neutral(T)),
        ('SiGe grade 3 um depleted, tau 1 us', lambda T: grade_depleted(T, 3.0, 1e-6)),
        ('SiGe grade 3 um depleted, tau 1 ms', lambda T: grade_depleted(T, 3.0, 1e-3)),
        ('SiGe grade 10 um depleted, tau 1 ms', lambda T: grade_depleted(T, 10.0, 1e-3)),
    ]
    rows = []
    for name, f in cases:
        rows.append((name, f(135.0), f(100.0), f(77.0), t_max(f)))
    lines = ['# Dark current of a graded Ge absorber on a p-channel Skipper CCD', '',
             'e/pix/day, 15 um pixels; budget %.0e e/pix/day. Script: `scripts/dark_grade.py`.' % TARGET, '',
             f'n_i at 135 K: Si {ni(0.0, 135):.1e} cm^-3, Ge {ni(1.0, 135):.1e} cm^-3 '
             f'(Eg {eg_sige(0.0, 135):.3f} / {eg_sige(1.0, 135):.3f} eV).', '',
             '| layer | 135 K | 100 K | 77 K | T_max (budget) |', '|---|---|---|---|---|']
    for name, a, b, c, tm in rows:
        lines.append(f'| {name} | {a:.1e} | {b:.1e} | {c:.1e} | {tm:.0f} K |')
    open(os.path.join(RES, 'dark_grade.md'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    T = np.linspace(60, 160, 101)
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    style = [('k', '-'), ('tab:blue', '--'), ('tab:red', '-'), ('tab:red', '--'), ('tab:red', ':')]
    labels = ['Si bulk (675 um)', 'Ge absorber, undepleted (1 um)', 'depleted grade 3 um, tau 1 us',
              'depleted grade 3 um, tau 1 ms', 'depleted grade 10 um, tau 1 ms']
    for (name, f), (c, ls), lab in zip(cases, style, labels):
        ax.semilogy(T, [f(t) for t in T], color=c, ls=ls, label=lab)
    ax.axhline(TARGET, color='gray', lw=0.8)
    ax.text(61, TARGET * 1.6, 'budget 1e-3 e/pix/day', color='gray', fontsize=8)
    ax.axvline(135, color='gray', lw=0.8, ls=':')
    ax.text(136, 3e-8, '135 K', color='gray', fontsize=8)
    ax.set_xlabel('temperature (K)')
    ax.set_ylabel('dark current (e / pixel / day)')
    ax.set_ylim(1e-8, 1e10)
    ax.legend(fontsize=7, loc='upper left', frameon=False)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(FIG, f'dark_grade.{ext}'), dpi=200)


if __name__ == '__main__':
    main()
