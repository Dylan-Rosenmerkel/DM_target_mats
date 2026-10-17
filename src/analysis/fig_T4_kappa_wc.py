"""T4_kappa_wc: kappa_bg(omega_c) = 1 + (2/pi) int_{omega_c}^{20 eV} eps2/omega d omega vs the cut omega_c (plateau test).
Lines: continuous evaluation on the csv spectra; markers: values stored in kappa_<run>.json by gpaw_eps.py.
Run: python src/analysis/fig_T4_kappa_wc.py  ->  latex/figures/T4_kappa_wc.{pdf,png}"""
import numpy as np, matplotlib.pyplot as plt
from fig_T4_common import fs, RUNS, COLOR, MARK, spectrum, kappa_json, kappa_bg, WC_PLATEAU, available_tetra

fs.use()
fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.0))
wcs = np.linspace(0.1, 1.5, 141)
for j, d in enumerate('xz'):
    ax = axs[j]
    ax.axvspan(*WC_PLATEAU, color=fs.GRID, alpha=0.8, lw=0)
    for run, lab in RUNS + available_tetra():
        sp = spectrum(run, d); js = kappa_json(run)
        if sp is not None:
            w, enlf, elf = sp
            ax.plot(wcs, [kappa_bg(w, elf.imag, c) for c in wcs], color=COLOR[run], label=lab + ', LF')
            ax.plot(wcs, [kappa_bg(w, enlf.imag, c) for c in wcs], color=COLOR[run], ls='--', lw=1.0, label=lab + ', NLF')
        if js is not None:
            k = sorted(js[d]['kappa_bg_lf'], key=float)
            ax.plot([float(c) for c in k], [js[d]['kappa_bg_lf'][c] for c in k], MARK[run], color=COLOR[run], ms=4, ls='none')
            ax.plot([float(c) for c in k], [js[d]['kappa_bg_nlf'][c] for c in k], MARK[run], color=COLOR[run], ms=4, ls='none',
                    mfc='white')
    ax.set_xlim(0.1, 1.5); ax.set_ylim(8, 24)
    ax.set_xlabel(r'cut $\hbar\omega_c$ (eV)'); ax.set_title(rf'$\mathbf{{E}}\parallel {d}$')
    ax.text(0.3, 8.3, 'plateau\nwindow', ha='center', va='bottom', fontsize=7, color=fs.INK2)
axs[0].set_ylabel(r'$\kappa_{\rm bg}(\omega_c)$')
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=3, fontsize=7, bbox_to_anchor=(0.5, -0.12))
fig.tight_layout()
fs.save(fig, 'T4_kappa_wc')
