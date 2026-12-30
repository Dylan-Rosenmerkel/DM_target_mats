"""Simple version of the Fe-55 spectrum comparison: the measured background (narrow, fully collected clusters) is subtracted from the
data and from every prediction, leaving only the X-rays that lost part of their charge. Rebinned to 200 eV. Writes
figures/pcc_fe55_spectrum_simple.png."""
import os
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
A = np.load(os.path.join(HERE, 'results', 'pred_cicero_0.15_default_bs.npz')); M = np.load(os.path.join(HERE, 'results', 'pred_cicero_0.15_main_bs.npz'))
EC, B, F, bkg, tl = A['EC'], A['B'], A['F'], A['bkg'], A['tail'].astype(bool)
get = lambda D, k: D['pred'][list(D['names']).index(k)]
R = 4                                                          # 4 x 50 eV = 200 eV bins
idx = np.where(tl)[0]; idx = idx[: len(idx) // R * R].reshape(-1, R)
reb = lambda x: x[idx].sum(1)
E = EC[idx].mean(1)
data = reb(B - bkg); err = np.sqrt(reb(B + F))
fig, a = plt.subplots(figsize=(9, 6.0))
a.errorbar(E, data, yerr=err, fmt='o', color='k', ms=5, lw=1, label='measured', zorder=5)
for lab, p, c, lw, al, ls in (('best possible smooth fit (3 knobs)', A['beta'], 'C0', 6, 0.35, '-'),
                              ('this work (nothing adjusted)', get(A, 'this work'), 'C3', 2.4, 1, '-'),
                              ('our old version', get(M, 'H4 exp tail (no-fit)'), '0.45', 2, 1, '--'),
                              ("Paula's model (dead layer adjusted)", get(M, 'H2 as Paula|free shift'), 'C2', 2.4, 1, ':')):
    a.plot(E, reb(p - bkg), color=c, lw=lw, alpha=al, ls=ls, label=lab)
a.axhline(0, color='k', lw=0.6)
a.set(xlim=(0, 5.3), ylim=(-20, 330), xlabel='energy the detector reads (keV)   [true energy of every X-ray: 5.9 keV]',
      ylabel='X-rays per 0.2 keV')
a.set_title('X-rays that lost part of their charge at the back surface', fontsize=12)
a.text(0.15, 315, '← lost almost everything\n    (stopped right at the surface)', fontsize=9, color='0.35', va='top')
a.text(5.2, 315, 'lost a little →\n(stopped a bit deeper)', fontsize=9, color='0.35', va='top', ha='right')
a.legend(frameon=False, fontsize=9.5, loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=3)
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pcc_fe55_spectrum_simple.png'), dpi=160)
