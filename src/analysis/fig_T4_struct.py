"""T4_struct: relaxed (PBE internal z) vs experimental (COD 1008468) structure at 8^3: kappa_bg(0.3 eV) for each
direction/local-field setting (left) and the difference of the LF eps2 spectra, expt - relaxed (right).
Run: python src/analysis/fig_T4_struct.py  ->  latex/figures/T4_struct.{pdf,png}"""
import numpy as np, matplotlib.pyplot as plt
from fig_T4_common import fs, COLOR, kappa_json, spectrum

fs.use()
cats = [('x', 'lf', r'$x$, LF'), ('x', 'nlf', r'$x$, NLF'), ('z', 'lf', r'$z$, LF'), ('z', 'nlf', r'$z$, NLF')]
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), gridspec_kw={'width_ratios': [1, 1.4]})
for i, (run, lab) in enumerate([('r2scan_expt_k8', 'expt. structure'), ('r2scan_k8', 'relaxed structure')]):
    js = kappa_json(run)
    v = [js[d][f'kappa_bg_{t}']['0.3'] for d, t, _ in cats]
    x = np.arange(len(cats)) + (i - 0.5) * 0.36
    axs[0].bar(x, v, width=0.34, color=COLOR[run], label=lab)
    for xx, vv in zip(x, v):
        axs[0].text(xx, vv + 0.3, f'{vv:.1f}', ha='center', fontsize=6.5, color=fs.INK2)
axs[0].set_xticks(range(len(cats))); axs[0].set_xticklabels([c[2] for c in cats])
axs[0].set_ylabel(r'$\kappa_{\rm bg}(0.3$ eV$)$, $8^3$'); axs[0].set_ylim(0, 25); axs[0].legend(loc='upper right', fontsize=7)
for d, ls in (('x', '-'), ('z', '--')):
    w, _, e_ex = spectrum('r2scan_expt_k8', d); _, _, e_re = spectrum('r2scan_k8', d)
    axs[1].plot(w, e_ex.imag - e_re.imag, color=fs.SERIES[0], ls=ls, lw=1.0, label=rf'$\mathbf{{E}}\parallel {d}$')
axs[1].axhline(0, color=fs.INK2, lw=0.6)
axs[1].set_xlim(0.3, 8); axs[1].set_ylim(-6, 6)
axs[1].set_xlabel(r'$\hbar\omega$ (eV)'); axs[1].set_ylabel(r'$\Delta\varepsilon_2^{\rm LF}$ (expt $-$ relaxed)')
axs[1].legend(loc='upper right', fontsize=7)
fig.tight_layout()
fs.save(fig, 'T4_struct')
