"""T4_scissor: sensitivity of kappa_bg(0.3 eV) to a rigid shift Delta of all transition energies (scissor),
eps2(w) -> eps2(w - Delta) (Del Sole-Girlanda form), experimental structure 8^3, LF; exact shift vs first-order estimate
d kappa = -(2/pi) Delta int_{w_c} eps2/w^2 dw.
Run: python src/analysis/fig_T4_scissor.py  ->  latex/figures/T4_scissor.{pdf,png}"""
import numpy as np, matplotlib.pyplot as plt
from fig_T4_common import fs, spectrum, kappa_bg, WC_REF

fs.use()
D = np.linspace(-0.2, 0.3, 26)
fig, ax = plt.subplots(figsize=(3.6, 2.8))
for d, ls, mk in (('x', '-', 'o'), ('z', '--', 's')):
    w, _, elf = spectrum('r2scan_expt_k8', d); e2 = elf.imag
    k0 = kappa_bg(w, e2, WC_REF)
    ex = [kappa_bg(w, np.interp(w - x, w, e2, left=0.0), WC_REF) for x in D]
    m = w >= WC_REF; I2 = np.trapezoid(e2[m] / w[m] ** 2, w[m])
    ax.plot(D, ex, color=fs.SERIES[0], ls=ls, marker=mk, ms=3, markevery=5, label=rf'$\mathbf{{E}}\parallel {d}$, exact shift')
    ax.plot(D, k0 - 2 / np.pi * I2 * D, color=fs.SERIES[1], ls=ls, lw=1.0, label=rf'$\mathbf{{E}}\parallel {d}$, first order')
ax.axvline(0, color=fs.INK2, lw=0.6)
ax.set_xlabel(r'scissor shift $\Delta$ (eV)'); ax.set_ylabel(r'$\kappa_{\rm bg}(0.3$ eV$)$, LF')
ax.legend(fontsize=6.5, loc='lower left', ncol=2, columnspacing=0.8); ax.set_ylim(4, 24)
fig.tight_layout()
fs.save(fig, 'T4_scissor')
