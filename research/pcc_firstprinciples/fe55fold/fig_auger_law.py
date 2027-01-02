"""Auger temperature law: ours vs Bushick-Kioupakis, and what it does to the collection curve. -> figures/pcc_auger_law.png"""
import os, sys, json
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(TOP, 'auger'))
import fig_measured_cce as F  # noqa: E402  (black points + the same transform; rewrites its own figure unchanged)
import predict_cce as pc  # noqa: E402
D = np.load(os.path.join(HERE, 'results', 'pred_cicero_0.15_auger_bs.npz'))
BLUE, ORANGE, GRAY = '#257de0', '#f47230', '#666666'
fig, (a, b) = plt.subplots(1, 2, figsize=(13, 5.4))
# (a) slowdown 300 K -> 135 K
T = np.linspace(100, 320, 200)
a.axhspan(0.9, 1.1, color='0.88', lw=0); a.text(105, 1.03, 'measured total (Dziewior & Schmid): about flat', fontsize=9, color=GRAY)
a.plot(T, pc.bk_pa_T(T) / pc.bk_pa_T(300.0), color=ORANGE, lw=2, label='Bushick–Kioupakis, phonon-assisted (their fitted law)')
a.errorbar([135], [2.51 / 3.21], yerr=[0.78 * np.hypot(0.17 / 2.51, 0.33 / 3.21)], fmt='o', ms=9, color=BLUE, capsize=4,
           label='ours, phonon-assisted, converged runs (1e19)')
a.plot([135, 135], [1.98 / 4.25, 2.35 / 4.21], 'o', ms=9, mfc='white', mec=BLUE, mew=2, label='ours, phonon-assisted, earlier runs (1e19, 1e18)')
a.plot([135], [3.33 / 4.08], 's', ms=9, color='#00b894', label='ours, direct (no phonon)')
a.annotate('fewer phonons\nto absorb at 135 K', (160, float(pc.bk_pa_T(160.) / pc.bk_pa_T(300.))), (200, 0.47), fontsize=9,
           color=GRAY, arrowprops=dict(arrowstyle='->', color=GRAY))
a.set(xlim=(100, 320), ylim=(0.0, 1.2), xlabel='temperature (K)', ylabel='Auger rate relative to 300 K',
      title='(a) How much Auger slows down when cooled')
a.legend(frameon=False, fontsize=8.5, loc='lower right')
# (b) collection curves
k = slice(1, None, 3)
b.errorbar(F.z[k], F.y[k], xerr=F.zerr[k], fmt='o', color='k', ms=5, lw=1, label='measured (Fe-55 spectrum)', zorder=5)
rows = [('ours: PA 2.51 / 3.21 (converged 300 K)', 'ours (C₁₃₅ = 2.5e-31)', BLUE, '-'),
        ('Bushick-Kioupakis PA law', 'Bushick–Kioupakis law (1.85e-31)', ORANGE, '--'),
        ('flat 2.8e-31 (Dziewior-Schmid ~T-indep.)', 'flat, as measured (2.8e-31)', GRAY, ':')]
for key, lab, col, ls in rows:
    zz, yy, *_ = F.curve(F.get(D, key) - F.bkg)
    b.plot(zz, yy, color=col, lw=2.2, ls=ls, label=f'{lab}   χ² {F.chi(D, key):.0f}/103')
b.text(1.55, 0.30, 'All three bend at the same depth:\nAuger moves only the first ~0.5 µm.\nThe deep misfit is not Auger.',
       fontsize=9.5, color='0.2')
b.set(xlim=(0, 3.5), ylim=(0, 1), xlabel='depth below where collection starts (µm)', ylabel='fraction of charge collected',
      title='(b) Effect on the collection curve')
b.legend(frameon=False, fontsize=8.5, loc='lower right')
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pcc_auger_law.png'), dpi=160)
