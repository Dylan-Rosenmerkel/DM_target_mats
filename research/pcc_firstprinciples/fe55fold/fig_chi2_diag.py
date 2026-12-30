"""Why chi2 is high: our curve vs the best possible (free monotone) curve, and where the chi2 comes from -> figures/pcc_chi2_diag.png"""
import os, sys, io, contextlib, json
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, HERE)
with contextlib.redirect_stdout(io.StringIO()):
    import fig_measured_cce as M
d = json.load(open(os.path.join(HERE, 'results', 'chi2_diag.json'))); P = np.load(os.path.join(HERE, 'results', 'chi2_diag_pulls.npz'))
C = np.load(os.path.join(HERE, 'curves_default.npz'))
fig, (a, b) = plt.subplots(1, 2, figsize=(13.5, 5.2))
k = slice(1, None, 3)
kn = np.r_[d['flex_cce']['knots_um'], 6.0]; fx = np.r_[d['flex_cce']['phi'], 1.0]
a.plot(kn, fx, color='#555555', lw=2, ls='--', label=f"best possible curve (any shape)   χ² {d['flex']['chi2']:.0f}/{d['flex']['ndf']}")
a.plot(C['z_um'], np.maximum.accumulate(np.clip(C['phi'][0], 0, 1)), color='#d62728', lw=2.4,
       label=f"this work (nothing fitted)   χ² {d['phys']['this work']['chi2']:.0f}/{d['ndf_tail']}")
a.set(xlim=(0, 4.5), ylim=(0, 1.02), xlabel='depth below where collection starts (µm)', ylabel='fraction of charge collected',
      title='(a) Our curve vs the best curve the data allow')
a.legend(frameon=False, fontsize=9, loc='lower right')
E = P['E']
b.axhspan(-1, 1, color='0.9', zorder=0)
b.plot(E, P['flex'], 'o', color='#555555', ms=3.5, label='best possible curve')
b.plot(E, P['phys_0'], 'o', color='#d62728', ms=4, label='this work')
b.axhline(0, color='k', lw=0.8)
b.set(xlabel='energy read (keV)', ylabel='(data − model) / error', ylim=(-5, 5), title='(b) Where the χ² comes from (grey: ±1 error)')
b.legend(frameon=False, fontsize=9, loc='lower left')
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pcc_chi2_diag.png'), dpi=160)
