"""Alloying as the fix: (a, b) tune the absorber composition until Si's valence-band top falls inside its gap
(InxGa1-xAs, Hg1-xCdxTe; electron-affinity-rule edges, +-0.2 eV), (c) a graded alloy layer spreads a small step so the bias
field can carry holes across. Energies relative to Ev(Si). Writes figures/band_alloy.{png,pdf}."""
import os
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from ifx import materials as M, lowT   # noqa: E402

RED, OUT = '#c0392b', os.path.join(ROOT, 'figures')
PHI10, PHI77 = lowT.phi_min(10), lowT.phi_min(77)

ms = {m.name: m for m in M.load()}
EvSi = ms['Si'].Ev


def ingaas():
    xs, ev, ec = [], [], []
    for x in np.round(np.arange(0, 1.01, 0.1), 1):
        n = 'GaAs' if x == 0 else 'InAs' if x == 1 else f'In{x:.1f}Ga{1 - x:.1f}As'
        m = ms[n]
        xs.append(x); ev.append(m.Ev - EvSi); ec.append(m.Ec - EvSi)
    return np.array(xs), np.array(ev), np.array(ec)


def hgcdte():
    # same model as data/wide_screen_materials.json: Ev = Ev(CdTe) + 0.35 (1 - x), Eg from Hansen et al. at 10 K
    x = np.linspace(0.2, 1.0, 81)
    eg = -0.302 + 1.93 * x - 0.81 * x ** 2 + 0.832 * x ** 3 + 5.35e-4 * 10 * (1 - 2 * x)
    ev = -(4.28 + 1.606) + 0.35 * (1 - x) - EvSi
    return x, ev, ev + eg


def comp_panel(ax, x, ev, ec, xlabel, title):
    ok = (ev <= 0) & (ec >= PHI10)
    ax.fill_between(x, ev, ec, color='0.93', lw=0)
    ax.plot(x, ec, 'k', lw=1.8); ax.plot(x, ev, 'k', lw=1.8)
    ax.axhline(0, color=RED, lw=1.4, ls='--')
    ax.text(x[0], 0.04, r'$E_v$(Si)', color=RED, fontsize=9, va='bottom')
    if ok.any():
        ax.axvspan(x[ok].min(), x[ok].max(), color=RED, alpha=0.08, lw=0)
        ax.text(x[ok].mean(), 1.45, 'works at 10 K', color=RED, fontsize=9, ha='center')
    ax.text(x[-1], ec[-1] + 0.05, r'$E_c$', ha='right', fontsize=10)
    ax.text(x[-1], ev[-1] - 0.12, r'$E_v$', ha='right', fontsize=10)
    ax.set_xlabel(xlabel, fontsize=10); ax.set_ylabel(r'energy relative to $E_v$(Si) (eV)', fontsize=10)
    ax.set_title(title, fontsize=11, loc='left'); ax.set_ylim(-0.9, 1.6)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)


fig, axs = plt.subplots(1, 3, figsize=(12, 3.9), gridspec_kw=dict(width_ratios=[1, 1, 1.15]))
comp_panel(axs[0], *ingaas(), r'In fraction $x$ in In$_x$Ga$_{1-x}$As', r'(a) Tune InGaAs')
comp_panel(axs[1], *hgcdte(), r'Cd fraction $x$ in Hg$_{1-x}$Cd$_x$Te', r'(b) Tune HgCdTe')

# (c) graded alloy between absorber and Si, under the bias field
ax = axs[2]
xa, xg = 0.25, 0.55                      # absorber | grade | Si
ev = [(0, 0.15), (xa, 0.15), (xg, 0.22), (1, 0.62)]
ec = [(0, 0.75), (xa, 0.75), (xg, 1.39), (1, 1.79)]
ax.fill_between([p[0] for p in ev], [p[1] for p in ev], [p[1] for p in ec], color='0.93', lw=0)
for line in (ev, ec):
    ax.plot(*zip(*line), color='k', lw=1.8)
ax.plot([xa, xg], [0.15, 0.0], color='0.5', lw=1.0, ls='--')
ax.text(xg - 0.02, -0.12, 'same grade,\nno field', fontsize=8.5, color='0.4', ha='right', va='top')
for xv in (xa, xg):
    ax.axvline(xv, color='0.6', lw=0.8, ls=':')
ax.plot(0.1, 0.07, 'o', ms=7, mfc='white', mec=RED, mew=1.6, zorder=5)
path = [(0.13, 0.07), (xa, 0.07), (xg, 0.14), (0.92, 0.47)]          # hole follows Ev, just below it
ax.plot(*zip(*path[:-1]), color=RED, lw=1.6)
ax.annotate('', xy=path[-1], xytext=path[-2], arrowprops=dict(arrowstyle='->', color=RED, lw=1.6))
ax.text(0.03, 0.82, r'$E_c$', fontsize=10); ax.text(0.03, 0.2, r'$E_v$', fontsize=10)
ax.text(xa / 2, -0.75, 'absorber', ha='center', fontsize=10)
ax.text((xa + xg) / 2, -0.75, 'graded\nalloy', ha='center', fontsize=10)
ax.text((1 + xg) / 2, -0.75, 'Si (depleted)', ha='center', fontsize=10)
ax.text(0.78, -0.3, r'works if $qE > \Delta E / L$', fontsize=9.5, ha='center')
ax.set_title('(c) Grade a small step', fontsize=11, loc='left')
ax.set_xlim(0, 1); ax.set_ylim(-0.9, 1.85); ax.axis('off')

fig.tight_layout()
os.makedirs(OUT, exist_ok=True)
for ext in ('png', 'pdf'):
    fig.savefig(os.path.join(OUT, f'band_alloy.{ext}'), dpi=200, bbox_inches='tight')
