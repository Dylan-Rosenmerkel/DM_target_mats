"""First CCDarkSens C++ projections for a DFT material: 90% CL sigma_e limits (ccdarksens_scan_generic, CCDarkSens 1 kg-yr pattern
projection with its dark current) for Si and SrCd2Sb2, both through the elf backend and our DFT packages; solid with the large-q tail,
dashed without (heavy mediator; the dashed SrCd2Sb2 curve is also the 50 eV-cutoff package). Top: the CCDarkSens pattern
projection; bottom: n_e = 1-20 with the dark current of CCDarkSens's SrCd2Sb2 dark-photon scans (dc1e3). Inputs: data/benchmarks/integration/cpp_scan_*.json (integrations/ccdarksens/run_cpp_trial.py).
Output: latex/figures/cpp_limits.pdf/.png
"""
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
B = os.path.join(ROOT, 'data', 'benchmarks', 'integration')
BLUE, ORANGE, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#222222', '#6b6b6b', '#e4e4e0'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'xtick.color': MUTED, 'ytick.color': MUTED,
                     'axes.spines.top': False, 'axes.spines.right': False})


def load(label):
    f = os.path.join(B, f'cpp_scan_{label}.json')
    if not os.path.exists(f):
        return None
    r = json.load(open(f))['result']
    pts = [(m, s) for m, s in zip(r['mchi_MeV'], r['sigma_UL_cm2']) if s > 0 and s < 1e-27]
    return list(zip(*pts)) if pts else None


fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.8), sharex=True)
ANA = (('', 'pattern ROI, dark current 4.1e-4 e$^-$/pix/yr'), ('_ne20', '$n_e$ = 1-20, dark current 1e-3 e$^-$/pix/day'))
for row, (tag, ana) in enumerate(ANA):
    for col_i, med in enumerate(('heavy', 'light')):
        ax = axes[row, col_i]
        for mat, col, name in (('Si', BLUE, 'Si'), ('SrCd2Sb2', ORANGE, 'SrCd$_2$Sb$_2$')):
            d = load(f'{mat}_{med}_lq{tag}')
            if d:
                ax.loglog(*d, color=col, lw=2, label=f'{name}')
            d0 = load(f'{mat}_{med}') if (med == 'heavy' and not tag) else None
            if d0:
                ax.loglog(*d0, color=col, lw=1.2, ls='--', label=f'{name}, no large-$q$ tail')
        ax.grid(color=GRID, lw=0.6, which='major'); ax.set_axisbelow(True); ax.set_xlim(0.5, 1000)
        ax.set_title(f'({"abcd"[2 * row + col_i]}) {med} mediator; {ana}', fontsize=7.5, loc='left', color=INK)
        if row == 1:
            ax.set_xlabel(r'$m_\chi$ (MeV)')
        if col_i == 0:
            ax.set_ylabel(r'90% CL $\bar\sigma_e$ (cm$^2$)')
axes[0, 0].legend(frameon=False, fontsize=7, loc='upper right')
fig.tight_layout()
fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'cpp_limits.pdf'))
fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'cpp_limits.png'), dpi=150)
