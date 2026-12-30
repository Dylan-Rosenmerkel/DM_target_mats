"""Plot of the measurement-anchored corrections (corrections_scan.py), exponential tail and 900 C diffusion tail.
Writes figures/corrections.png."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import corrections_scan as cs  # noqa: E402  (reruns the scan, ~1 min)
r, cm = cs.r, cs.cm
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.8), sharey=True)
sty = [('computed C(T)', 'fp', 'as now (no fit)', 'k', '-', 2.4),
       ('T-indep', 'fp', '+ Auger temperature-independent (measured)', '#1f77b4', '--', 1.8),
       ('computed C(T)', 'fp_anchor300', '+ mobility anchored to 300 K measurement', '#2ca02c', '--', 1.8),
       ('T-indep', 'fp_anchor300', 'both corrections', '#d62728', '-', 2.4)]
for a, tname in zip(ax, ('exp tail', 'diffusion tail 900 C')):
    tab = cs.tabs[tname]
    for aname, mob, lab, col, ls, lw in sty:
        C = cs.Cfp if aname.startswith('computed') else 2.8e-31
        phi = r.run('H4', tab, mob, C)
        a.plot(r.ZG + cm.D_STACK_UM, phi, color=col, ls=ls, lw=lw, label=lab)
    a.plot(cm.FE55_OUTER_UM, (0.1, 0.5, 0.9), 'ko', ms=8, mfc='w', mew=2, label='Fe-55 10/50/90 % points', zorder=5)
    a.axvspan(0, cm.D_STACK_UM, color='0.92', zorder=0)
    a.set_xlim(1, 6); a.set_ylim(-0.02, 1.04); a.grid(alpha=0.3)
    a.set_xlabel('depth from the outer back surface (µm)')
ax[0].set_title('(a) doping tail: SIMS slope extrapolated (current default)', fontsize=10.5)
ax[1].set_title('(b) doping tail: phosphorus diffusion, 900 °C equivalent', fontsize=10.5)
ax[0].set_ylabel('collection probability')
ax[0].legend(fontsize=8.5, loc='lower right')
fig.tight_layout(); fig.savefig(os.path.join(HERE, 'figures', 'corrections.png'), dpi=150)
