"""Figure of the measured-curve vetting by data splits (vet_split.py) -> figures/pcc_vet_split.png
(a) depth of 50 % collection of the free (unfolded) curve, per subset: one average slant vs the slant mixture of the source geometry
(b) the same for slices of distance from the back Fe-55 strip, against the slice's mean cos: with the right slant model the depth
    must not depend on the slice
"""
import os, json
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
R = json.load(open(os.path.join(HERE, 'results', 'vet_split.json')))
M = json.load(open(os.path.expanduser('~/work/dmt_fppcc/vet_split/meta.json')))['subsets']
q50 = lambda r: r['flex_q'][1]
fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.4), gridspec_kw=dict(width_ratios=[1.5, 1]))
names = [n for n in R if not n.startswith('x:') and n != 'no ecc/npix cut']   # that one keeps muon tracks: not a valid variant
y = np.arange(len(names))[::-1]
for k, (sl, c, lab, dy) in enumerate((('single', '#888888', 'one average angle (before)', 0.17), ('mix_fit', 'C3', 'angle spread (default now)', -0.17))):
    v = [q50(R[n][sl]) if sl in R[n] and 'flex_q' in R[n][sl] else np.nan for n in names]
    ax[0].plot(v, y + dy, 'o', color=c, ms=5, label=lab)
    a = R['all'][sl]['flex_q'][1]; ax[0].axvline(a, color=c, lw=1, ls='--')
ax[0].set_yticks(y); ax[0].set_yticklabels([f"{n}  ({M[n]['n_back'] / 1000:.1f}k)" for n in names], fontsize=7.5)
ax[0].set_xlabel('depth of 50 % collection of the best free curve [µm below where collection starts]'); ax[0].set_xlim(0.3, 1.6)
ax[0].set_title('(a) every subset of the data', fontsize=10, loc='left'); ax[0].legend(fontsize=8, loc='lower right')
xs_n = [n for n in R if n.startswith('x:')]
xc_mm = [0.5 * sum(map(float, n[2:].split('-'))) * 15e-3 for n in xs_n]
for sl, c, lab in (('single', '#888888', 'one average angle'), ('mix_fit', 'C3', 'angle spread')):
    for bk, mk, ls in (('bkg_backfrac', 'o', '-'), ('bkg_area', 's', '--')):
        ys = [q50(R[n][f'{sl}|{bk}']) for n in xs_n]
        ax[1].plot(xc_mm, ys, mk + ls, color=c, ms=6, mfc=c if bk == 'bkg_backfrac' else 'white',
                   label=f'{lab}; background ∝ {"back counts" if bk == "bkg_backfrac" else "area"}')
for x, n in zip(xc_mm, xs_n):
    ax[1].text(x, 1.62, f"cos {M[n]['mean_cos_fit']:.2f}", ha='center', fontsize=7.5, color='0.35')
ax[1].set_ylim(0.55, 1.68)
ax[1].set_xlabel('slice centre: distance from the source-side edge [mm]'); ax[1].set_ylabel('depth of 50 % collection [µm]')
ax[1].set_title('(b) slices by distance from the back source', fontsize=10, loc='left'); ax[1].legend(fontsize=7.5, loc='upper left', bbox_to_anchor=(0, 0.93))
fig.tight_layout(); os.makedirs(os.path.join(TOP, 'figures'), exist_ok=True)
fig.savefig(os.path.join(TOP, 'figures', 'pcc_vet_split.png'), dpi=150)
print('wrote figures/pcc_vet_split.png')
