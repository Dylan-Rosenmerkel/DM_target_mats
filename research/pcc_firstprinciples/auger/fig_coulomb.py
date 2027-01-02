"""Coulomb enhancement g(T, n) and what it does to the absolute Auger coefficient -> figures/pcc_coulomb_enh.png"""
import json, os
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, '..', 'results')
rows = json.load(open(os.path.join(RES, 'coulomb_enh.json')))['rows']
g = lambda T, n: [r['g'] for r in rows if r['T'] == T and r['n'] == n][0]
BLUE, ORANGE, GRAY = '#257de0', '#f47230', '#666666'
fig, (a, b) = plt.subplots(1, 2, figsize=(13, 5.2))
for T, col in ((135, BLUE), (300, ORANGE)):
    n = np.array([r['n'] for r in rows if r['T'] == T]); gg = np.array([r['g'] for r in rows if r['T'] == T])
    a.plot(n, gg, 'o-', color=col, lw=2, label=f'this calculation, {T} K')
    alt = np.array([r['altermatt'] for r in rows if r['T'] == T])
    a.plot(n, alt, ls=':', color=col, lw=1.6, label=f'empirical (Altermatt 1997), {T} K')
a.axvspan(1e19, 2e20, color='0.92', lw=0); a.text(1.3e19, 60, 'our back\nlayer', fontsize=9, color=GRAY)
a.set(xscale='log', yscale='log', ylim=(0.8, 200), xlabel='electron density (cm⁻³)', ylabel='Auger enhancement g',
      title='(a) Electron–hole attraction speeds up Auger')
a.legend(frameon=False, fontsize=8.5, loc='lower left')
# (b) absolute C at 300 K and 135 K (our counting = physical), 1e-31 cm^6/s
pts = {(300, 1e18): (0.40, 0.29), (300, 1e19): (0.41, 0.36), (300, 1e20): (0.45, 0.52),
       (135, 1e18): (0.46, 0.19), (135, 1e19): (0.333, 0.267), (135, 1e20): (0.387, 0.183)}
x = np.arange(3); w = 0.36
for j, (T, col) in enumerate(((300, ORANGE), (135, BLUE))):
    base = np.array([sum(pts[(T, n)]) for n in (1e18, 1e19, 1e20)])
    enh = base * np.array([g(T, n) for n in (1e18, 1e19, 1e20)])
    b.bar(x + (j - 0.5) * w, enh, w * 0.92, color=col, alpha=0.35, label=f'{T} K, × enhancement')
    b.bar(x + (j - 0.5) * w, base, w * 0.92, color=col, label=f'{T} K, calculated (direct + phonon)')
b.axhspan(2.5, 3.1, color='0.85', lw=0); b.text(2.45, 2.62, 'measured, 300 K\n(Dziewior & Schmid)', fontsize=8.5, color=GRAY, ha='right')
b.set_xticks(x, ['1e18', '1e19', '1e20']); b.set(xlabel='electron density (cm⁻³)', ylabel='Auger coefficient (10⁻³¹ cm⁶/s)',
      title='(b) It closes most of the gap to the measured size')
b.legend(frameon=False, fontsize=8.5, loc='upper left')
fig.tight_layout(); fig.savefig(os.path.join(HERE, '..', 'figures', 'pcc_coulomb_enh.png'), dpi=160)
