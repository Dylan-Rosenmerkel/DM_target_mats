"""Why Paula's H2/H3 and our first-principles curve have different SHAPES, on the same (current-CCD) doping profile.

Top: the net force on a hole, in kT per micron (= d ln p0 / dz, smoothed over 0.2 um); positive pushes it toward the depleted
bulk (collection), negative pushes it back toward the back surface (loss). Bottom: the collection curves. Depth is measured
from the start of the silicon, so no dead layer enters. Writes figures/why_shapes_differ.png.
"""
import os, sys
import numpy as np
from scipy.ndimage import uniform_filter1d
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import compare_paula_recomputed as r  # noqa: E402
from compare_paula import cm, pc  # noqa: E402

pc.set_bgn(pc.BGN_DEFAULT); C = r.auger_C()
tab = r.cp.cur_table(r.ZG)
z = r.ZG
M = [('H2', 'arora', 2.8e-31, 'Paula H2 (Slotboom)', '#cc79a7'), ('H3', 'arora', 2.8e-31, 'Paula H3 (del Alamo)', '#e6a817'),
     ('H4', 'fp', C, 'this work', 'k')]
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(2, 1, figsize=(8, 8), sharex=True, gridspec_kw=dict(height_ratios=[1, 1.3]))
for m, mob, Cc, lab, col in M:
    push = uniform_filter1d(np.gradient(cm.log_p0(m, z, T=135., table=tab), z), 41)
    phi = r.run(m, tab, mob, Cc)
    ax[0].plot(z, push, color=col, lw=2.2 if col == 'k' else 1.8, label=lab)
    ax[1].plot(z, phi, color=col, lw=2.4 if col == 'k' else 1.8, label=lab)
ax[0].axhline(0, color='0.3', lw=1)
ax[0].fill_between([0, 4], 0, 9, color='#2ca02c', alpha=0.06); ax[0].fill_between([0, 4], -5, 0, color='#d62728', alpha=0.06)
ax[0].text(3.9, 7.8, 'pushed INTO the silicon → collected', ha='right', fontsize=9.5, color='#2ca02c')
ax[0].text(3.9, -4.3, 'pushed BACK to the surface → lost', ha='right', fontsize=9.5, color='#d62728')
ax[0].set_ylim(-5, 9); ax[0].set_ylabel('force on a hole (kT per µm)')
ax[0].set_title('Same doping profile, same starting point of the silicon', fontsize=11)
ax[0].legend(fontsize=9, loc='upper center')
ax[1].plot(np.array(r.cp.FE55_OUTER_UM) - cm.D_STACK_UM, (0.1, 0.5, 0.9), 'ko', ms=7, mfc='w', mew=1.8, label='Fe-55, read from the spectrum')
ax[1].set_ylim(-0.02, 1.04); ax[1].set_xlim(0, 4); ax[1].set_ylabel('collection probability')
ax[1].set_xlabel('depth below the start of the silicon (µm)'); ax[1].legend(fontsize=9, loc='lower right')
for a in ax: a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(pc.FIG, 'why_shapes_differ.png'), dpi=150)
