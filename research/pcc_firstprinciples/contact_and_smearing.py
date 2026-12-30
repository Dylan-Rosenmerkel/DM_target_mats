"""Why the no-fit collection curve starts as a straight line at the poly/Si interface, and what rounds it.

(a) contact: S from the ohmic (thermionic) 2.2e6 cm/s down to a fully reflecting contact (S = 0).
(b) depth smearing: a 5.9 keV Fe-55 photoelectron deposits its charge over its range (Kanaya-Okayama ~0.5 um in Si), and the SIMS
    depth axis and the interface position carry ~0.1 um. The measured collection for an event centred at z is the average of
    phi over that spread; shown here as a Gaussian of sigma 0.1 / 0.2 um (phi = 0 inside the dead stack).
Writes figures/contact_and_smearing.png and results/contact_and_smearing.json.
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import compare_paula_recomputed as r  # noqa: E402
from compare_paula import cm, pc, cross  # noqa: E402

pc.set_bgn(pc.BGN_DEFAULT); C = r.auger_C()
tab = cm.sims_doping_table(r.lam_tail(os.path.join(pc.ROOT, 'data', 'pcc', 'sims_back_P_digitized.json'), cm.SIMS_END_UM),
                           z_grid=r.ZG)
pc.set_transport('fp', 'fossum')
zo = r.ZG + cm.D_STACK_UM
Ss = [(cm.s_ohmic(135.), 'ohmic, 2.2e6 cm/s (default)'), (1e5, '1e5 cm/s'), (1e4, '1e4 cm/s'), (0.0, 'reflecting, S = 0')]
phis = {lab: np.asarray(cm.cce('H4', r.ZG, S_cm_s=S, T=135., C_auger=C, table=tab)) for S, lab in Ss}
pc.set_transport()

# smearing on a uniform outer-depth grid including the dead stack (phi = 0 there)
x = np.arange(0, 9.5, 0.005); base = np.interp(x, zo, phis[Ss[0][1]], left=0.0, right=1.0)
def smear(f, s):
    k = np.arange(-5 * s, 5 * s + 1e-9, 0.005); g = np.exp(-0.5 * (k / s) ** 2); g /= g.sum()
    fp = np.r_[np.zeros(len(k)), f, np.ones(len(k))]
    return np.convolve(fp, g, mode='same')[len(k):-len(k)]
sm = {0.1: smear(base, 0.1), 0.2: smear(base, 0.2)}
out = {'contact': {lab: cross(zo, p) for lab, p in phis.items()},
       'phi_at_interface': {lab: float(p[0]) for lab, p in phis.items()},
       'smear': {f'sigma_{s}': cross(x, f) for s, f in sm.items()}, 'fe55_outer_um': list(cm.FE55_OUTER_UM)}
json.dump(out, open(os.path.join(pc.RES, 'contact_and_smearing.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))

import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(12, 5.6), sharey=True)
cols = ['k', '#1f77b4', '#2ca02c', '#d62728']
for (S, lab), c in zip(Ss, cols):
    ax[0].plot(zo, phis[lab], color=c, lw=2.2 if c == 'k' else 1.5, label=lab)
ax[1].plot(x, base, 'k', lw=2.2, label='no smearing (point collection)')
for s, c in ((0.1, '#1f77b4'), (0.2, '#d62728')):
    ax[1].plot(x, sm[s], color=c, lw=1.6, label=f'smeared over the charge cloud, sigma {s} µm')
for a in ax:
    a.axvspan(0, cm.D_STACK_UM, color='0.92', zorder=0)
    a.plot(cm.FE55_OUTER_UM, (0.1, 0.5, 0.9), 'ko', ms=7, mfc='w', mew=1.8, label='Fe-55 10/50/90 % points')
    a.set_xlim(1, 5); a.set_ylim(-0.02, 1.04); a.grid(alpha=0.3); a.set_xlabel('depth from the outer back surface (µm)')
    a.legend(fontsize=8.5, loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=2, frameon=False)
ax[0].set_ylabel('collection probability')
ax[0].set_title('(a) loosening the contact: hole recombination velocity S', fontsize=10.5)
ax[1].set_title('(b) what Fe-55 sees: collection averaged over the charge cloud', fontsize=10.5)
fig.tight_layout(); fig.savefig(os.path.join(pc.FIG, 'contact_and_smearing.png'), dpi=150)
