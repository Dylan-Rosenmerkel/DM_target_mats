"""T1 figure: kinematically allowed (q, omega) regions overlaid on two model energy-loss functions.

Allowed region for DM mass m: omega <= q v_max - q^2/(2 m), v_max = v_E + v_esc (from v_min(q,omega) <= v_max).
Backgrounds: (a) ideal isotropic gapped Dirac ELF (v_F = 4e-4, 2Delta = 5 meV, kappa = 40, g = 2, Lambda = 200 eV);
             (b) Mermin electron gas, n = 1e22 cm^-3, m = m_e, gamma = 0.2 eV (hbar omega_p = 3.7 eV), evaluated at max(q, 10 eV).
Cells below 1e-2 (a) / 1e-6 (b) of the panel maximum are left white.
Run: OMP_NUM_THREADS=1 nice python src/analysis/fig_T1_kinematics.py
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from fig_T1_common import C, D, IDEAL, elf_dirac, N_EG, VMAX
from figstyle import use, save, SERIES, SEQ_CMAP, INK, INK2

use()
q = np.geomspace(0.3, 3e4, 420)
w = np.geomspace(1e-3, 30, 380)
Q, W = np.meshgrid(q, w, indexing='ij')

QFLOOR = 10.0   # Mermin evaluated at max(q, 10 eV): q->0 limit is reached there, below it the formula loses precision
maps = {}
maps['dirac'] = np.vstack([elf_dirac(Q[i:i + 30], W[i:i + 30]) for i in range(0, q.size, 30)])
with np.errstate(all='ignore'):
    maps['eg'] = np.vstack([D.elf(D.mermin(np.maximum(Q[i:i + 30], QFLOOR), W[i:i + 30], N_EG, 0.2)) for i in range(0, q.size, 30)])
maps['eg'] = np.clip(np.nan_to_num(maps['eg'], nan=0.0), 0, None)
DYN = {'dirac': 1e-2, 'eg': 1e-6}

masses = [(1e4, '10 keV', '-'), (1e5, '100 keV', '--'), (1e6, '1 MeV', '-.'), (1e7, '10 MeV', ':')]
fig, axs = plt.subplots(1, 2, figsize=(6.8, 3.0), sharey=True)
titles = {'dirac': r'(a) ideal gapped Dirac, $v_F=4\times10^{-4}$, $2\Delta=5$ meV, $\kappa=40$',
          'eg': r'(b) Mermin electron gas, $n=10^{22}$ cm$^{-3}$'}
for ax, key in zip(axs, ['dirac', 'eg']):
    M = maps[key]
    top = M.max()
    Mm = np.ma.masked_less_equal(M, top * DYN[key] * 0.999)
    pc = ax.pcolormesh(q, w, Mm.T, cmap=SEQ_CMAP, norm=LogNorm(top * DYN[key], top), shading='auto', rasterized=True)
    cb = fig.colorbar(pc, ax=ax, pad=0.02, fraction=0.05)
    cb.set_label(r'$\mathcal{W}(q,\omega)=\mathrm{Im}[-1/\epsilon]$', fontsize=7.5); cb.ax.tick_params(labelsize=6.5)
    for i, (m, lab, ls) in enumerate(masses):
        qq = np.geomspace(0.3, 2 * m * VMAX, 600)
        ww = qq * VMAX - qq**2 / (2 * m)
        ok = ww > 0
        ax.plot(qq[ok], ww[ok], ls=ls, color=SERIES[i + 1] if i < 3 else SERIES[4], lw=1.3,
                label=r'$m_\chi=$' + lab)
    ax.plot(q, q * VMAX, color=INK, lw=0.8, ls=(0, (1, 1)), label=r'$\omega=v_{\max}q$ ($m_\chi\to\infty$)')
    if key == 'dirac':
        ax.plot(q, np.sqrt((IDEAL['vF'] * q) ** 2 + 4 * IDEAL['Delta'] ** 2), color=INK2, lw=0.8,
                label=r'$\omega=\sqrt{v_F^2q^2+4\Delta^2}$')
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(q[0], q[-1]); ax.set_ylim(w[0], w[-1])
    ax.set_xlabel(r'$q$ [eV]')
    ax.set_title(titles[key], loc='left', fontsize=7.5)
axs[0].set_ylabel(r'$\omega$ [eV]')
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=3, fontsize=7, bbox_to_anchor=(0.5, -0.12))
fig.tight_layout()
save(fig, 'T1_kinematics')
print('omega_max:', [(lab, 0.5 * m * VMAX**2) for m, lab, _ in masses])
print('q_max = 2 m v_max:', [(lab, 2 * m * VMAX) for m, lab, _ in masses])
