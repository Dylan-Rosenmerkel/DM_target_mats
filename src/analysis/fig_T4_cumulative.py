"""T4_cumulative: running KK integral kappa_bg(omega_c=0.3 eV; Omega) = 1 + (2/pi) int_{0.3}^{Omega} eps2/omega vs the upper
limit Omega (top), and the contribution of each energy window (bottom), LF, both directions.
Run: python src/analysis/fig_T4_cumulative.py  ->  latex/figures/T4_cumulative.{pdf,png}"""
import numpy as np, matplotlib.pyplot as plt
from fig_T4_common import fs, RUNS, COLOR, spectrum, kappa_bg, WC_REF

fs.use()
EDGES = [0.3, 0.5, 1, 2, 3, 5, 10, 20.01]
fig, axs = plt.subplots(2, 2, figsize=(7.0, 4.8))
for j, d in enumerate('xz'):
    for i, (run, lab) in enumerate(RUNS):
        w, enlf, elf = spectrum(run, d)
        m = w >= WC_REF
        Om = w[m]
        cum = [kappa_bg(w, elf.imag, WC_REF, wmax=o) for o in Om]
        axs[0, j].plot(Om, cum, color=COLOR[run], label=lab + ', LF')
        parts = [kappa_bg(w, elf.imag, a, wmax=b) - 1 for a, b in zip(EDGES[:-1], EDGES[1:])]
        x = np.arange(len(parts)) + (i - 1) * 0.27
        axs[1, j].bar(x, parts, width=0.26, color=COLOR[run], label=lab)
    axs[0, j].set_xscale('log'); axs[0, j].set_xlim(0.3, 20); axs[0, j].set_ylim(1, 22)
    axs[0, j].set_xlabel(r'upper limit $\hbar\Omega$ (eV)'); axs[0, j].set_title(rf'$\mathbf{{E}}\parallel {d}$')
    axs[1, j].set_xticks(np.arange(len(EDGES) - 1))
    axs[1, j].set_xticklabels([f'{a:g}–{b:.0f}' if b > 1 else f'{a:g}–{b:g}' for a, b in zip(EDGES[:-1], EDGES[1:])],
                              rotation=30, fontsize=7)
    axs[1, j].set_xlabel(r'window $[\omega_a,\omega_b]$ (eV)'); axs[1, j].set_ylim(0, 6)
axs[0, 0].set_ylabel(r'$\kappa_{\rm bg}(0.3\,{\rm eV};\Omega)$')
axs[1, 0].set_ylabel(r'$\frac{2}{\pi}\int_{\omega_a}^{\omega_b}\varepsilon_2/\omega\,d\omega$')
axs[0, 0].legend(loc='upper left', fontsize=7); axs[1, 1].legend(loc='upper left', fontsize=7)
fig.tight_layout()
fs.save(fig, 'T4_cumulative')
