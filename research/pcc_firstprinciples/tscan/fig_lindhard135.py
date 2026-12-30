"""Thomas-Fermi vs Lindhard screening of the Coulomb enhancement of Auger at 135 K, against the Fe-55 spectrum -> figures/pcc_auger_lindhard.png
TAG env: fold tag (default _t135lind_bs; after the seed-202 map: _t135lind2_bs)."""
import os, sys, io, contextlib
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(TOP, 'fe55fold'), os.path.join(TOP, 'deep')]
with contextlib.redirect_stdout(io.StringIO()):
    import fig_measured_cce as F
    import ctn_fit as CF
    import scan as S
TAG = os.environ.get('TAG', '_t135lind_bs')
D = np.load(os.path.join(TOP, 'fe55fold', 'results', f'pred_cicero_0.15{TAG}.npz'))
TF, LI = CF.laws(src='tf'), CF.laws(src='lindhard')
rows = [('default (measured 300 K x our old ratio)', 'current default', '#f47230', '-', 2.2, S.C0),
        ('calc x g_eh (Lindhard)', 'calculated, e–h attraction (Lindhard)', '#257de0', '-', 2.4, LI['abs'](135.0)),
        ('calc x g_eh (TF)', 'calculated, e–h attraction (Thomas–Fermi)', '#257de0', ':', 2.0, TF['abs'](135.0)),
        ('calc x g_eh g_ee (Lindhard)', 'calculated, e–h attraction + e–e repulsion', '#888888', '--', 2.0, LI['abs_ee'](135.0))]
fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5.4))
nn = np.logspace(18, np.log10(2e20), 60)
for key, lab, col, ls, lw, C in rows:
    a.plot(nn, np.asarray(C(nn)) * 1e31, color=col, ls=ls, lw=lw, label=lab)
a.axhspan(1.8, 2.2, color='0.85', zorder=0); a.text(2.2e19, 2.27, 'what the Fe-55 data prefer', fontsize=9, color='0.35')
a.set(xscale='log', ylim=(0, 5), xlabel='electron density (cm⁻³)', ylabel='Auger coefficient at 135 K (10⁻³¹ cm⁶/s)',
      title='(a) Auger rate at 135 K')
a.legend(frameon=False, fontsize=8.5, loc='upper right')
k = slice(1, None, 3)
b.errorbar(F.z[k], F.y[k], xerr=F.zerr[k], fmt='o', color='k', ms=5, lw=1, label='measured (Fe-55 spectrum)', zorder=5)
for key, lab, col, ls, lw, C in rows:
    zz, yy, *_ = F.curve(F.get(D, key) - F.bkg)
    b.plot(zz, yy, color=col, ls=ls, lw=lw, label=f'χ² {F.chi(D, key):.0f}/103')
b.set(xlim=(0, 3.0), ylim=(0, 1), xlabel='depth below where collection starts (µm)', ylabel='fraction of charge collected',
      title='(b) Collection curve')
b.legend(frameon=False, fontsize=8.5, loc='lower right')
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pcc_auger_lindhard.png'), dpi=160)
