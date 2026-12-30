"""Decision figure (Dec 18): collection curve with and without the high-density phonon-assisted Auger refit and the 18-band direct Auger
(auger/hd_refit.py -> results/auger_hd_factor.json, curves from fe55fold/gaps_curves.py). -> figures/hd_decision.png"""
import os, sys, json
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({   # same journal style as paper/scripts/make_figs.py
    'font.family': 'serif', 'font.serif': ['cmr10', 'CMU Serif', 'DejaVu Serif'], 'mathtext.fontset': 'cm',
    'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False, 'font.size': 8, 'axes.labelsize': 8,
    'xtick.labelsize': 7.5, 'ytick.labelsize': 7.5, 'legend.fontsize': 7, 'axes.linewidth': 0.6, 'lines.linewidth': 1.0,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.minor.visible': True, 'ytick.minor.visible': True, 'legend.frameon': False})


def tag(ax, s):
    ax.text(0.0, 1.015, s, transform=ax.transAxes, fontsize=8, ha='left', va='bottom')
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
d = np.load(os.path.join(HERE, 'curves_gaps.npz')); names = list(d['names']); z = d['z_um']
hd = json.load(open(os.path.join(TOP, 'results', 'auger_hd_factor.json')))['rows']
chi = json.load(open(os.path.join(HERE, 'results', 'chi2_diag_gaps.json')))['phys']
A, B = 'this work', 'Auger: phonon-assisted part re-extrapolated (high density)'
fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.4), gridspec_kw=dict(wspace=0.3))
a.errorbar([r['n'] for r in hd], [r['factor'] for r in hd],
           yerr=[[r['factor'] - r['factor_lo'] for r in hd], [r['factor_hi'] - r['factor'] for r in hd]], fmt='o', color='k', ms=3, capsize=1.5, lw=0.8)
import sys as _s; _s.path.insert(0, HERE)
F8 = json.load(open(os.path.join(TOP, 'results', 'auger_ctn_fit.json'))); F18 = json.load(open(os.path.join(TOP, 'results', 'auger_ctn_fit_hot18.json')))
def _part(F, k, n):
    x = np.log10(n) - 19
    return np.exp(np.array([1.0, x, x * x, 0.0]) @ np.array(F[k]['p']))
nn = np.logspace(18.9, np.log10(2.1e20), 60)
a.plot(nn, [(_part(F18, 'direct', v) + _part(F8, 'pa', v)) / (_part(F8, 'direct', v) + _part(F8, 'pa', v)) for v in nn], '-.', color='#c0392b',
       label='18-band direct')
a.plot([], [], 'o', color='k', ms=3, label='high-density refit'); a.legend(loc='upper right', fontsize=6.5)
a.axhline(1, color='0.6', lw=0.6); a.set_xscale('log')
a.set(xlabel=r'$n$ (cm$^{-3}$)', ylabel=r'factor on the total $C$, 135 K', ylim=(0.8, 2.0)); tag(a, '(a)')
d2 = np.load(os.path.join(HERE, 'curves_hot18.npz')); n2 = list(d2['names'])
chi2_ = json.load(open(os.path.join(HERE, 'results', 'chi2_diag_hot18.json')))['phys']
H1, H2 = 'Auger: direct from the 18-function model', 'Auger: 18-function direct + high-density refit'
for src, nms, nm, ls, col, lab, cc in ((d, names, A, '-', 'k', 'default', chi), (d, names, B, '--', '#1f5fa8', 'high-density refit', chi),
                                       (d2, n2, H1, '-.', '#c0392b', '18-band direct', chi2_), (d2, n2, H2, ':', '#7a7a7a', 'both', chi2_)):
    p = np.maximum.accumulate(np.clip(src['phi'][nms.index(nm)], 0, 1))
    b.plot(src['z_um'], p, ls, color=col, label=f"{lab} ({np.interp(0.5, p, src['z_um']):.2f}, {cc[nm]['chi2']:.0f})")
b.set(xlim=(0, 3), ylim=(0, 1.02), xlabel=r'$z$ ($\mu$m)', ylabel=r'$\phi(z)$'); b.legend(loc='lower right', fontsize=6.5, handlelength=1.8, title=r'($z_{50}$ in $\mu$m, $\chi^2$/103)', title_fontsize=6.5); tag(b, '(b)')
fig.savefig(os.path.join(TOP, 'figures', 'hd_decision.png'), dpi=200, bbox_inches='tight', pad_inches=0.02); print('wrote figures/hd_decision.png')
