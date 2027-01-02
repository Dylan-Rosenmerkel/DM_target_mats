"""Collection depth vs operating temperature and back-layer doping -> figures/pcc_vs_T.png"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import private_data  # noqa: E402
_MP = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'fe55fold', 'results', 'measured_points.json')
_PTS = json.load(open(_MP))['depths_um'] if os.path.exists(_MP) else private_data.need('fe55_depths')   # measured 10/50/90 % (fig_measured_cce.py)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); RES = os.path.join(TOP, 'results')
R = json.load(open(os.path.join(RES, 'pcc_vs_T.json')))['rows']; W = json.load(open(os.path.join(RES, 'why_T.json')))
get = lambda law, f, q: (np.array([r['T'] for r in R if r['law'] == law and r['f'] == f]), np.array([r[q] for r in R if r['law'] == law and r['f'] == f]))
BLUE, ORANGE, AQUA, GRAY = '#257de0', '#f47230', '#00b894', '#666666'
fig, (a, b, c) = plt.subplots(1, 3, figsize=(17, 5.2), gridspec_kw=dict(width_ratios=[1, 1, 1.1]))
for q, lab in (('z90', '90 %'), ('z50', '50 %'), ('z10', '10 %')):
    T, y = get('abs', 1.0, q); a.plot(T, y, 'o-', color=BLUE, lw=2, ms=5)
    T, y2 = get('anch', 1.0, q); a.plot(T, y2, 's--', color=ORANGE, lw=1.6, ms=4)
    a.text(305, y[-1], lab, va='center', fontsize=9, color='0.25')
a.plot([135] * 3, _PTS, '*', color='k', ms=13, label='Fe-55 data, 135 K')
a.plot([], [], 'o-', color=BLUE, label='Auger: fully calculated, three-body (default)')
a.plot([], [], 's--', color=ORANGE, label='Auger: measured 300 K size × calculated T law')
a.set(xlim=(90, 330), ylim=(0, 3.1), xlabel='operating temperature (K)', ylabel='depth where collection reaches 10/50/90 % (µm)',
      title='(a) Colder: charge is lost deeper')
a.legend(frameon=False, fontsize=8.3, loc='upper right')
for f, col, ls in ((0.5, AQUA, ':'), (1.0, BLUE, '-'), (2.0, GRAY, '--')):
    T, y = get('abs', f, 'z50'); b.plot(T, y, 'o', color=col, ls=ls, lw=2, ms=5, label=f'layer doping ×{f:g}')
    T, y = get('abs', f, 'z90'); b.plot(T, y, 's', color=col, ls=ls, lw=1.4, ms=4)
b.text(95, 2.95, 'squares: 90 %   circles: 50 %', fontsize=8.5, color=GRAY)
b.set(xlim=(90, 310), ylim=(0, 3.1), xlabel='operating temperature (K)', ylabel='depth (µm)',
      title='(b) More back-layer doping: deeper loss')
b.legend(frameon=False, fontsize=8.5, loc='upper right')
labs = ['push/pull\nbalance', 'D = µkT', 'hole\nmobility', 'gap\nnarrowing', 'Auger']
def parts(key, T1):
    r = W[key]; base = r['all at 135 K'][1]
    stat = r[f'statistics (kT) -> {T1} K'][1] - base
    return [W[f'Dfixed_{T1}'] - base, stat - (W[f'Dfixed_{T1}'] - base), r[f'hole mobility -> {T1} K'][1] - base,
            r[f'gap narrowing -> {T1} K'][1] - base, r[f'Auger -> {T1} K'][1] - base]
W['Dfixed_100'] = W['135->100']['Dfixed: kT -> 100 K, D unchanged'][1]; W['Dfixed_300'] = W['135->300']['Dfixed: kT -> 300 K, D unchanged'][1]
x = np.arange(len(labs)); w = 0.38
c.bar(x - w / 2, parts('135->100', 100), w, color=BLUE, label='135 → 100 K')
c.bar(x + w / 2, parts('135->300', 300), w, color=ORANGE, label='135 → 300 K')
c.axhline(0, color='0.5', lw=0.8); c.set_xticks(x, labs, fontsize=9)
c.set(ylabel='shift of the 50 % depth (µm)', title='(c) What causes it: one ingredient at a time')
c.legend(frameon=False, fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pcc_vs_T.png'), dpi=160)
