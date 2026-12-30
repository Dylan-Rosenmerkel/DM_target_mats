"""What moves the start of the collection curve (first ~1 um) on the default profile -> figures/pcc_start_knobs.png"""
import os, sys, io, contextlib
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, HERE)
with contextlib.redirect_stdout(io.StringIO()):
    import fig_measured_cce as F
D = np.load(os.path.join(HERE, 'results', 'pred_cicero_0.15_start_bs.npz'))
fig, a = plt.subplots(figsize=(8.5, 5.6))
k = slice(1, None, 2)
a.errorbar(F.z[k], F.y[k], xerr=F.zerr[k], fmt='o', color='k', ms=5, lw=1, label='measured (Fe-55 spectrum)', zorder=5)
rows = [('default', 'default (our Auger, our hole speed)', '#f47230', '-', 2.4),
        ('Auger: Bushick-Kioupakis T law', 'Auger weaker (Bushick–Kioupakis law)', '#257de0', '-', 2.0),
        ('hole mobility x1.3', 'holes 30 % faster', '#00b894', '--', 2.0),
        ('gap narrowing rpa_ema', 'gap-narrowing variant (rpa_ema)', '#666666', ':', 2.0)]
for key, lab, col, ls, lw in rows:
    zz, yy, *_ = F.curve(F.get(D, key) - F.bkg)
    a.plot(zz, yy, color=col, lw=lw, ls=ls, label=f'{lab}   χ² {F.chi(D, key):.0f}/103')
a.text(1.05, 0.12, 'All three fixes do the same thing:\nholes survive a bit farther in the\nheavily doped first micron.', fontsize=9.5, color='0.25')
a.set(xlim=(0, 2.4), ylim=(0, 1), xlabel='depth below where collection starts (µm)', ylabel='fraction of charge collected',
      title='The start of the curve: what lifts it onto the data')
a.legend(frameon=False, fontsize=8.5, loc='upper left')
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pcc_start_knobs.png'), dpi=160)
