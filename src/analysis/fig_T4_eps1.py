"""T4_eps1: eps1(omega) of SrSn2As2 (GPAW r2SCAN RPA, q->0), E||x and E||z, LF and NLF.
Run: python src/analysis/fig_T4_eps1.py  ->  latex/figures/T4_eps1.{pdf,png}"""
import numpy as np, matplotlib.pyplot as plt
from fig_T4_common import fs, RUNS, COLOR, spectrum

fs.use()
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), sharey=True)
for j, d in enumerate('xz'):
    for run, lab in RUNS[:2]:
        w, enlf, elf = spectrum(run, d)
        m = w >= 0.15 if run == 'r2scan_k8' and d == 'z' else w >= 0
        axs[j].plot(w[m], elf.real[m], color=COLOR[run], label=lab + ', LF')
        if run == RUNS[0][0]:
            axs[j].plot(w, enlf.real, color=COLOR[run], ls='--', lw=1.1, label=lab + ', NLF')
    axs[j].axhline(0, color=fs.INK2, lw=0.6)
    axs[j].set_xlim(0, 12); axs[j].set_ylim(-12, 32)
    axs[j].set_xlabel(r'$\hbar\omega$ (eV)')
    axs[j].set_title(rf'$\mathbf{{E}}\parallel {d}$')
axs[0].set_ylabel(r'$\varepsilon_1(\omega)$')
axs[1].legend(loc='upper right', fontsize=7)
fig.tight_layout()
fs.save(fig, 'T4_eps1')
