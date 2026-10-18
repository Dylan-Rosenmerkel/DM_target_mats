"""T3 figure: functional calibration on measured gaps, before and after the QE self-consistent SOC correction.

Data: data/benchmarks/soc_correction.json (dft/benchmark/soc_correction.py). Output: latex/figures/T3_calibration.{pdf,png}
"""
import os, json, numpy as np
import matplotlib.pyplot as plt
from figstyle import use, save, ENTITY, INK2, MUTED

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
T = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'soc_correction.json')))
MATS = ['InSb', 'InAs', 'GaSb', 'PbTe', 'SnTe', 'Bi2Se3']
LAB = {'Bi2Se3': r'Bi$_2$Se$_3$'}
use()
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.2), gridspec_kw=dict(width_ratios=[1.5, 1], wspace=0.32))
x = np.arange(len(MATS))
for i, m in enumerate(MATS):
    a.plot([i - 0.38, i + 0.38], [1e3 * T[m]['eg_expt']] * 2, color=INK2, lw=2.0, label='measured' if i == 0 else None)
for dx, (xc, name, mk) in zip((-0.22, 0.0, 0.22), (('pbe', 'PBE+SOC', 's'), ('r2scan', 'r2SCAN+SOC', 'o'), ('tb09', 'TB09', 'D'))):
    raw = np.array([1e3 * T[m][xc]['gpaw'] for m in MATS]); cor = np.array([1e3 * T[m][xc]['corrected'] for m in MATS])
    c = ENTITY[name]
    a.scatter(x + dx, raw, marker=mk, facecolors='none', edgecolors=c, s=22, lw=0.9)
    a.scatter(x + dx, cor, marker=mk, color=c, s=22, label=name.replace('r2SCAN', r'r$^2$SCAN').replace('TB09', 'TB09+SOC'))
    for xi, y0, y1 in zip(x + dx, raw, cor):
        if abs(y1 - y0) > 25:
            a.annotate('', (xi, y1), (xi, y0), arrowprops=dict(arrowstyle='->', color=c, lw=0.7))
a.axhline(0, color=MUTED, lw=0.6); a.axvline(3.5, color=MUTED, lw=0.6, ls=':')
a.text(3.55, 860, 'inverted (TI):\nband gap', fontsize=6.5, color=INK2, va='top')
a.set_xticks(x); a.set_xticklabels([LAB.get(m, m) for m in MATS], fontsize=7.5); a.grid(axis='x', visible=False)
a.set_ylim(-520, 900); a.set_ylabel('gap (meV; signed: $<0$ = wrongly inverted)')
a.set_title('(a) open: GPAW non-self-consistent SOC; filled: corrected', loc='left', fontsize=8.5)
a.legend(loc='lower right', fontsize=6.5, ncol=2)
d = [1e3 * T[m]['delta_soc'] for m in MATS]
b.bar(range(len(MATS)), d, color=ENTITY['QE'], width=0.6)
for i, v in enumerate(d):
    b.text(i, v + (8 if v >= 0 else -8), f'{v:+.0f}', ha='center', va='bottom' if v >= 0 else 'top', fontsize=7, color=INK2)
b.set_xticks(range(len(MATS))); b.set_xticklabels([LAB.get(m, m) for m in MATS], fontsize=7.5)
b.axhline(0, color=MUTED, lw=0.6); b.set_ylim(-220, 340)
b.set_ylabel(r'$\Delta_{\rm SOC}$ (meV)'); b.set_title('(b) QE scSOC $-$ GPAW nscSOC (PBE)', loc='left', fontsize=8.5)
save(fig, 'T3_calibration')
