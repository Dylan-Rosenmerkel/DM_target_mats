"""Lattice accuracy of the automated relaxation (autorelax) per functional and material, against the room-temperature measurements:
static DFT (open markers) and DFT + zero-point/thermal expansion to 300 K from the MACE quasi-harmonic calculation (filled).
Data: data/benchmarks/autorelax_validation.md numbers (data/dmchain/*_autorelax*/v1/relax.json), data/benchmarks/thermal_lattice_*.json.
Output: latex/figures/lattice_accuracy.pdf/.png
"""
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
COL = {'PBE': '#e34948', 'PBEsol': '#1baf7a', 'r2SCAN': '#2a78d6', 'r2SCAN-D4': '#6250d6', 'MACE': '#eda100'}
INK, MUTED, GRID = '#222222', '#6b6b6b', '#e4e4e0'
# static errors (%) vs measurement, from the autorelax runs and the MACE check
STATIC = {
    'Si a': {'PBE': 0.82, 'PBEsol': 0.14, 'r2SCAN': 0.35, 'MACE': 0.16},
    'GaAs a': {'PBE': 1.64, 'PBEsol': 0.13, 'r2SCAN': 0.13, 'MACE': 0.79},
    'SrSn2As2 a': {'PBE': 1.65, 'PBEsol': 0.22, 'r2SCAN': 0.89, 'r2SCAN-D4': 0.53, 'MACE': 1.18},
    'SrSn2As2 c': {'PBE': 1.90, 'PBEsol': -0.99, 'r2SCAN': 0.90, 'r2SCAN-D4': 0.25, 'MACE': -0.76},
    'SrCd2Sb2 a': {'PBEsol': -0.07, 'r2SCAN': 0.90, 'r2SCAN-D4': 0.45, 'MACE': 1.32},
    'SrCd2Sb2 c': {'PBEsol': -1.31, 'r2SCAN': 0.73, 'r2SCAN-D4': 0.20, 'MACE': 0.14},
}


def shift(row):
    m, ax = row.split()
    r = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', f'thermal_lattice_{m}.json')))['results']['300K']
    return r['da_over_a_pct'] if ax == 'a' else r.get('dc_over_c_pct', r['da_over_a_pct'])


plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'xtick.color': MUTED, 'ytick.color': INK,
                     'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(figsize=(7.2, 3.8))
rows = list(STATIC)[::-1]
funcs = ['PBE', 'PBEsol', 'r2SCAN', 'r2SCAN-D4', 'MACE']
for i, row in enumerate(rows):
    sh = shift(row)
    for j, f in enumerate(funcs):
        if f not in STATIC[row]:
            continue
        y = i + (j - 2) * 0.14
        s = STATIC[row][f]; t = ((1 + s / 100) * (1 + sh / 100) - 1) * 100
        ax.plot([s, t], [y, y], color=COL[f], lw=1, alpha=0.5)
        ax.plot(s, y, 'o', ms=5, mfc='white', mec=COL[f], mew=1.5)
        ax.plot(t, y, 'o', ms=5.5, color=COL[f], mec='white', mew=0.6)
ax.axvspan(-0.3, 0.3, color=GRID, zorder=0)
ax.axvline(0, color=MUTED, lw=0.8)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r.replace('2', '$_2$') for r in rows])
ax.set_xlabel('lattice error vs room-temperature measurement (%)   [open: static DFT, filled: + zero-point/thermal to 300 K]')
ax.tick_params(axis='y', length=0); ax.grid(axis='x', color=GRID, lw=0.6); ax.set_axisbelow(True)
from matplotlib.lines import Line2D
names = {'PBE': 'PBE', 'PBEsol': 'PBEsol', 'r2SCAN': 'r$^2$SCAN', 'r2SCAN-D4': 'r$^2$SCAN-D4', 'MACE': 'MACE (ML, r$^2$SCAN-trained)'}
ax.legend([Line2D([], [], marker='o', ls='', color=COL[f], mec='white', ms=6) for f in funcs], [names[f] for f in funcs],
          frameon=False, fontsize=7.5, loc='upper left')
ax.set_title('Automated relaxation: lattice accuracy (gray band: $\\pm0.3\\%$ target)', fontsize=9, loc='left', color=INK)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'lattice_accuracy.pdf'))
fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'lattice_accuracy.png'), dpi=160)
