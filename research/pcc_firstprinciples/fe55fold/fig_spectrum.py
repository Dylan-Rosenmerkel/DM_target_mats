"""The measured back-side Fe-55 spectrum (CICERO Image_5, 135 K) with the spectra predicted by each collection curve.
Writes figures/pcc_fe55_spectrum.png."""
import os
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
A = np.load(os.path.join(HERE, 'results', 'pred_cicero_0.15_default_bs.npz')); M = np.load(os.path.join(HERE, 'results', 'pred_cicero_0.15_main_bs.npz'))
EC, B, F, tl = A['EC'], A['B'], A['F'], A['tail'].astype(bool)
sig = np.sqrt(np.maximum(B + F, 1.0))
get = lambda D, k: D['pred'][list(D['names']).index(k)]
chi = lambda p: float((((B - p) / sig)[tl] ** 2).sum())
rows = [('free empirical fit (3 parameters)', A['beta'], 'C0', 5, 0.35, '-'),
        ('this work: our SIMS + old-CCD SIMS shape deeper, nothing free', get(A, 'this work'), 'C3', 2, 1, '-'),
        ('current default (exponential tail), nothing free', get(M, 'H4 exp tail (no-fit)'), '0.45', 2, 1, '--'),
        ('Paula H2, dead layer fitted', get(M, 'H2 as Paula|free shift'), 'C2', 2, 1, ':')]
fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 7.5), sharex=True, gridspec_kw=dict(height_ratios=[2.2, 1]))
a1.errorbar(EC[tl], B[tl], yerr=np.sqrt(B[tl]), fmt='o', ms=3, color='k', lw=0.8, label='back-side data (37,178 clusters)', zorder=5)
for lab, p, c, lw, al, ls in rows:
    a1.plot(EC[tl], p[tl], color=c, lw=lw, alpha=al, ls=ls, label=f'{lab}   χ² {chi(p):.0f}')
    if lw < 5 or True:
        a2.plot(EC[tl], ((B - p) / sig)[tl], color=c, lw=lw if lw < 5 else 3, alpha=al, ls=ls)
a1.set_ylim(0, 230); a1.set_ylabel('clusters per 50 eV')
a1.legend(frameon=False, fontsize=9, loc='upper left'); a1.set_title('Fe-55 back side: the partial-collection tail below the peaks (0.15–5.3 keV, 103 bins)')
a2.axhline(0, color='k', lw=0.8); a2.axhspan(-2, 2, color='0.92', zorder=0)
a2.set(ylabel='(data − model) / σ', xlabel='measured energy (keV)', ylim=(-8, 8), xlim=(0.15, 5.3))
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pcc_fe55_spectrum.png'), dpi=160)
for lab, p, *_ in rows:
    print(f'{chi(p):6.0f}  {lab}')
