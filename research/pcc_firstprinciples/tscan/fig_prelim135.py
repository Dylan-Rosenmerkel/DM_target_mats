"""PRELIMINARY: Auger laws at 135 K (partial C(T,n) map) -> figures/pcc_auger_laws_135_prelim.png"""
import os, sys, io, contextlib
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(TOP, 'fe55fold'), os.path.join(TOP, 'deep')]
with contextlib.redirect_stdout(io.StringIO()):
    import fig_measured_cce as F
    import ctn_fit as CF
    import scan as S  # noqa: F401  (deep/, for the default law)
D = np.load(os.path.join(TOP, 'fe55fold', 'results', 'pred_cicero_0.15_t135_bs.npz'))
L = CF.laws()
rows = [('default (measured 300 K x our old ratio)', 'current default', '#f47230', '-', 2.4, S.C0),
        ('calculated + Coulomb enhancement (no measured input)', 'calculated + Coulomb enhancement (no measured input)', '#257de0', '-', 2.4, L['abs'](135.0)),
        ('measured 300 K x calculated T dependence (same n)', 'measured 300 K size × calculated T law', '#00b894', '--', 2.0, L['anch'](135.0)),
        ('calculated, no enhancement', 'calculated, no enhancement', '#666666', ':', 2.0, L['calc'](135.0))]
fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5.4))
nn = np.logspace(18, np.log10(2e20), 60)
for key, lab, col, ls, lw, C in rows:
    a.plot(nn, np.asarray(C(nn)) * 1e31, color=col, ls=ls, lw=lw, label=lab)
a.set(xscale='log', ylim=(0, 3.2), xlabel='electron density (cm⁻³)', ylabel='Auger coefficient at 135 K (10⁻³¹ cm⁶/s)',
      title='(a) The Auger laws at 135 K')
a.legend(frameon=False, fontsize=8.5, loc='lower left')
k = slice(1, None, 3)
b.errorbar(F.z[k], F.y[k], xerr=F.zerr[k], fmt='o', color='k', ms=5, lw=1, label='measured (Fe-55 spectrum)', zorder=5)
for key, lab, col, ls, lw, C in rows:
    zz, yy, *_ = F.curve(F.get(D, key) - F.bkg)
    b.plot(zz, yy, color=col, ls=ls, lw=lw, label=f'χ² {F.chi(D, key):.0f}/103')
b.set(xlim=(0, 3.0), ylim=(0, 1), xlabel='depth below where collection starts (µm)', ylabel='fraction of charge collected',
      title='(b) Collection curve (PRELIMINARY: map at 135/185 K only)')
b.legend(frameon=False, fontsize=8.5, loc='lower right')
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pcc_auger_laws_135_prelim.png'), dpi=160)
