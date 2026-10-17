"""T4_kconv: k-point convergence of kappa_bg(0.3 eV) (LF solid markers, NLF open) vs k-grid N (N^3 Gamma-centred).
Point integration (eta = 0.05 eV) at the relaxed (4^3, 8^3) and experimental (8^3) structures; tetrahedron runs
(experimental structure, 6^3, 8^3) are added automatically if their kappa_*.json exist.
Run: python src/analysis/fig_T4_kconv.py  ->  latex/figures/T4_kconv.{pdf,png}"""
import numpy as np, matplotlib.pyplot as plt
from fig_T4_common import fs, COLOR, MARK, kappa_json, available_tetra

fs.use()
SETS = [(r'relaxed, point ($\eta=0.05$ eV)', [('r2scan_k4', 4), ('r2scan_k8', 8)], 'r2scan_k8'),
        (r'expt., point ($\eta=0.05$ eV)', [('r2scan_expt_k8', 8)], 'r2scan_expt_k8')]
tet = [(r, int(r.split('_k')[1].split('_')[0])) for r, _ in available_tetra()]
if tet:
    SETS.append((r'expt., tetrahedron', tet, tet[0][0]))
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9))
for j, d in enumerate('xz'):
    ax = axs[j]
    for lab, pts, ck in SETS:
        N = [n for _, n in pts]
        lf = [kappa_json(r)[d]['kappa_bg_lf']['0.3'] for r, _ in pts]
        nlf = [kappa_json(r)[d]['kappa_bg_nlf']['0.3'] for r, _ in pts]
        ax.plot(N, lf, marker=MARK[ck], color=COLOR[ck], label=lab + ', LF')
        ax.plot(N, nlf, marker=MARK[ck], color=COLOR[ck], ls='--', mfc='white', lw=1.0, label=lab + ', NLF')
    ax.set_xlabel(r'$k$ grid $N$ ($N^3$)'); ax.set_xticks([4, 6, 8, 10, 12]); ax.set_xlim(3, 13); ax.set_ylim(10, 24)
    ax.set_title(rf'$\mathbf{{E}}\parallel {d}$')
    if not tet:
        ax.text(10.0, 11, 'tetrahedron 6$^3$/8$^3$\npending', ha='center', fontsize=7, color=fs.MUTED)
axs[0].set_ylabel(r'$\kappa_{\rm bg}(\omega_c=0.3$ eV$)$')
axs[1].legend(loc='upper left', fontsize=6.5)
fig.tight_layout()
fs.save(fig, 'T4_kconv')
