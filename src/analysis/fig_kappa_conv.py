"""SrSn2As2 background dielectric constant vs k grid (r2SCAN RPA+LF, experimental structure, w_c = 0.3 eV) -> latex/figures/kappa_conv.png"""
import json, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); D = f'{R}/dft/SrSn2As2/runs/kappa'
K = [8, 10, 12]; js = [json.load(open(f'{D}/kappa_r2scan_expt_k{k}.json')) for k in K]
fig, ax = plt.subplots(figsize=(4.6, 3.0))
for d, c, lab in (('x', '#2a78d6', 'in-plane (E || x)'), ('z', '#e8692f', 'along c (E || z)')):
    for wc, ls, mk in (('0.3', '-', 'o'), ('0.5', '--', 's')):
        ax.plot(K, [j[d]['kappa_bg_lf'][wc] for j in js], ls=ls, marker=mk, color=c, label=f'{lab}, $\\omega_c$={wc} eV')
ax.set_xlabel('$k$ grid $N$ ($N^3$)'); ax.set_ylabel('$\\kappa_{\\rm bg}$'); ax.set_xticks(K); ax.set_ylim(8, 22)
ax.grid(color='#e4e4e0', lw=0.5); ax.legend(fontsize=6.5, frameon=False, loc='center right')
ax.set_title('SrSn$_2$As$_2$ background screening (r$^2$SCAN RPA+LF)', fontsize=8, loc='left')
fig.tight_layout(); fig.savefig(f'{R}/latex/figures/kappa_conv.png', dpi=170)
