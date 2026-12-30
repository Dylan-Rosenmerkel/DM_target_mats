"""Three-body Coulomb factor of eeh Auger vs the pair models, and the Fe-55 test -> figures/pcc_auger_3body.png"""
import os, sys, io, contextlib, json
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(TOP, 'fe55fold')]
with contextlib.redirect_stdout(io.StringIO()):
    import fig_measured_cce as F
R = [r for r in json.load(open(os.path.join(TOP, 'results', 'coulomb_3body.json')))['rows'] if r['T'] == 135.0]
n = np.array([r['n'] for r in R]); geh = np.array([r['g_eh_fd'] for r in R]); gee = np.array([r['g_ee_pair'] for r in R])
g3 = np.array([r['g3'] for r in R])
D = np.load(os.path.join(TOP, 'fe55fold', 'results', 'pred_cicero_0.15_t135_3b_bs.npz'))
CC = np.load(os.path.join(HERE, 'curves_135_3b.npz'))
fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5.2))
a.plot(n, g3, 'o-', color='#257de0', lw=2.6, label='full three-body, path-integral Monte Carlo (default)')
a.plot(n, geh, '-', color='#f47230', lw=2, label='e–h attraction only')
a.plot(n, geh ** 2 * gee, ':', color='#555555', lw=2, label='product of the three pair factors')
a.plot(n, geh * gee, '--', color='#999999', lw=2, label='e–h × e–e only (used before: wrong)')
a.set(xscale='log', yscale='log', xlabel='electron density (cm⁻³)', ylabel='Coulomb enhancement of the Auger rate',
      title='(a) Coulomb enhancement at 135 K')
a.legend(frameon=False, fontsize=8.5, loc='upper right')
k = slice(1, None, 3)
b.errorbar(F.z[k], F.y[k], xerr=F.zerr[k], fmt='o', color='k', ms=5, lw=1, label='measured (Fe-55 spectrum)', zorder=5)
for key, col, ls, lab in (('calc x full three-body factor', '#257de0', '-', 'full three-body (default)'),
                          ('default: calc x e-h attraction (Lindhard)', '#f47230', '-', 'e–h only'),
                          ('calc x e-h x e-e (pair model, wrong)', '#999999', '--', 'e–h × e–e')):
    zz, yy, *_ = F.curve(F.get(D, key) - F.bkg)
    zc, pc_ = CC['z_um'], np.maximum.accumulate(np.clip(CC['phi'][list(CC['names']).index(key)], 0, 1))
    zc = zc + zz[-1] - float(np.interp(yy[-1], pc_, zc)); mm = (zc > zz[-1]) & (pc_ > yy[-1])   # continue to 1 with its own curve
    b.plot(np.r_[zz, zc[mm]], np.r_[yy, pc_[mm]], color=col, ls=ls, lw=2.2, label=f'{lab}   χ² {F.chi(D, key):.0f}/103')
b.axhspan(0.9, 1.02, color='0.93', zorder=0)
b.set(xlim=(0, 4.5), ylim=(0, 1.02), xlabel='depth below where collection starts (µm)', ylabel='fraction of charge collected',
      title='(b) Collection curve, Auger fully calculated')
b.legend(frameon=False, fontsize=8.5, loc='lower right')
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pcc_auger_3body.png'), dpi=160)
