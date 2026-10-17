"""T4_eps2: eps2(omega) of SrSn2As2 (GPAW r2SCAN RPA, q->0) for E||x and E||z; full range and low-energy zoom.
Run: python src/analysis/fig_T4_eps2.py  ->  latex/figures/T4_eps2.{pdf,png}"""
import numpy as np, matplotlib.pyplot as plt
from fig_T4_common import fs, RUNS, COLOR, spectrum, WC_REF

fs.use()
fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.2))
for j, d in enumerate('xz'):
    for run, lab in RUNS:
        w, enlf, elf = spectrum(run, d)
        axs[0, j].plot(w, elf.imag, color=COLOR[run], label=lab + ', LF', lw=1.4 if run == RUNS[0][0] else 1.1)
        axs[1, j].semilogy(w[1:], elf.imag[1:], color=COLOR[run], label=lab + ', LF', lw=1.4 if run == RUNS[0][0] else 1.1)
        if run == RUNS[0][0]:
            axs[0, j].plot(w, enlf.imag, color=COLOR[run], ls='--', lw=1.1, label=lab + ', NLF')
            axs[1, j].semilogy(w[1:], enlf.imag[1:], color=COLOR[run], ls='--', lw=1.1, label=lab + ', NLF')
    axs[0, j].set_xlim(0, 12); axs[0, j].set_ylim(0, 40)
    if d == 'z':
        axs[0, j].annotate('relaxed-structure peak at 0.04 eV\n(off scale; see zoom below)', xy=(0.08, 39), xytext=(1.2, 33),
                           fontsize=7, color=fs.INK2, arrowprops=dict(arrowstyle='->', color=fs.INK2, lw=0.6))
    axs[0, j].set_title(rf'$\mathbf{{E}}\parallel {d}$' + (' (in plane)' if d == 'x' else ' (along $c$)'))
    axs[1, j].set_xlim(0, 1.5); axs[1, j].set_ylim(1e-2, 1e3)
    axs[1, j].axvline(WC_REF, color=fs.INK2, lw=0.8, ls=':')
    axs[1, j].text(WC_REF + 0.02, 3e2, r'$\omega_c=0.3$ eV', color=fs.INK2, fontsize=7.5)
    axs[1, j].set_xlabel(r'$\hbar\omega$ (eV)')
for i in range(2):
    axs[i, 0].set_ylabel(r'$\varepsilon_2(\omega)$' + ('' if i == 0 else ' (log scale)'))
axs[0, 0].legend(loc='upper right', fontsize=7)
axs[0, 0].set_xlabel(r'$\hbar\omega$ (eV)'); axs[0, 1].set_xlabel(r'$\hbar\omega$ (eV)')
fig.tight_layout()
fs.save(fig, 'T4_eps2')
