"""Figure for the CCDarkSens integration plan report: (a) mean electron number <n_e>(E) of the three ionization tables;
(b) summary of the first validation trials as ratios to their reference.
Inputs: data/dmchain/SrCd2Sb2/tb09_k664_r2z/ccdarksens/*.csv, CCDarkSens data/p100K_table.csv (CCDARKSENS_ROOT),
data/benchmarks/integration/trials.json, data/benchmarks/qcdark2_crosscheck.json. Output: latex/figures/plan_trials.pdf
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
CCD = dmt_expand(os.environ.get('CCDARKSENS_ROOT') or os.environ.get('CCD', '~/work/ccd_build/src'))
D = os.path.join(ROOT, 'data', 'dmchain', 'SrCd2Sb2', 'tb09_k664_r2z', 'ccdarksens')
BLUE, ORANGE, AQUA, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#1baf7a', '#222222', '#6b6b6b', '#e4e4e0'


def mean_n(path):
    a = np.loadtxt(path, delimiter=',')
    P = a[:, 1:]
    return a[:, 0], (P * np.arange(1, P.shape[1] + 1)).sum(1) / np.maximum(P.sum(1), 1e-30)


plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED,
                     'axes.spines.top': False, 'axes.spines.right': False})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 3.1), gridspec_kw=dict(width_ratios=[1, 1.15]))

for path, col, lab, xy in [(os.path.join(CCD, 'data', 'p100K_table.csv'), BLUE, 'Si (CCDarkSens p100K)', (41, 9.0)),
                           (os.path.join(D, 'ionization_table_cascadeMC.csv'), ORANGE, 'SrCd$_2$Sb$_2$, cascade MC', (16, 13.5)),
                           (os.path.join(D, 'p100K_gap0.630_eh2.552.csv'), AQUA, 'SrCd$_2$Sb$_2$, rescaled Si', (36, 15.6))]:
    E, n = mean_n(path)
    a1.plot(E, n, color=col, lw=2, label=lab)
a1.axvline(33.2, color=MUTED, lw=0.8, ls=':')
a1.annotate('rescaled table stops\ngrowing at 33 eV', (33.2, 13.4), (36, 4.5), fontsize=7.5, color=INK,
            arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.8))
a1.set_xlabel('deposited energy $E$ (eV)'); a1.set_ylabel(r'mean electrons $\langle n_e\rangle$')
a1.set_xlim(0, 50); a1.set_ylim(0, 21); a1.grid(color=GRID, lw=0.6); a1.set_axisbelow(True)
a1.legend(frameon=False, fontsize=7.5, loc='upper left')
a1.set_title('(a) charge yield tables', fontsize=9, loc='left', color=INK)

t = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'integration', 'trials.json')))
q = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'qcdark2_crosscheck.json')))
rows = [('elf backend vs dmtargets rate code', [0.9993, 0.9967, 0.9984, 1.0004, 0.9939, 1.0003, 0.9988, 0.9989, 0.9994, 0.9969]),
        ('elf vs QCDark2 rate code (Si)', list(q['rate_codes'].values())),
        ('CCDarkSens generator vs dmchain (I3)', [v['total_ratio'] for v in t['I3_end_to_end']['compare'].values()]),
        ('round trip via QCDark2 format (I4)', list(t['I4_round_trip_elf_over_qcdark2']['ratios'].values())),
        ('Si physics: QCDark2 / DarkELF', [v['qcdark2'] for k, v in q['physics_vs_darkelf'].items() if not k.startswith('heavy|100') and not k.startswith('heavy|1000')]),
        (r'Si physics: ours ($\eta\to0$) / DarkELF', [v['ours_gpaw_eta0'] for k, v in q['physics_vs_darkelf'].items() if not k.startswith('heavy|100') and not k.startswith('heavy|1000')]),
        ('Si pair energy: model / p100K', [3.74 / 3.8])]
for i, (lab, vals) in enumerate(rows[::-1]):
    v = np.array(vals)
    a2.hlines(i, v.min(), v.max(), color=BLUE, lw=2, alpha=0.35)
    a2.plot(v, np.full(len(v), i), 'o', ms=4.5, color=BLUE, mec='white', mew=0.8)
a2.axvspan(0.95, 1.05, color=GRID, zorder=0)
a2.axvline(1.0, color=MUTED, lw=0.8)
a2.set_yticks(range(len(rows))); a2.set_yticklabels([r[0] for r in rows[::-1]], fontsize=7.5)
a2.set_xlabel('ratio to reference (band: $\\pm5\\%$)'); a2.set_xlim(0.85, 1.32)
a2.tick_params(axis='y', length=0)
a2.set_title('(b) first validation trials', fontsize=9, loc='left', color=INK)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'plan_trials.pdf'))
fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'plan_trials.png'), dpi=150)
