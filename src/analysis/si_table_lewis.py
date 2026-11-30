"""Data-driven Si P(n_e|E) table with the most recent near-threshold measurement (Lewis et al., arXiv:2410.13033, EPJC 2025):
  E < 1.2 eV: no pair (p100K convention, gap 1.2 eV); 1.2-3.28 eV: one pair;
  3.28-7.76 eV: p1, p2 measured at 163 K (data/benchmarks/si_yield_data.json, linear interpolation between their energies; p3 = 0:
  measured < 1.5e-6); 7.76-10 eV: linear blend from the 7.76 eV measurement to p100K; >= 10 eV: p100K (Ramanathan & Kurinsky 2020).
The paper reports no temperature dependence over 163-233 K; 163 K is the closest to Skipper-CCD operation (~120-140 K).
Writes data/si_ionization/p100K_lewis2025.csv (CCDarkSens layout: E, P(1..20)) and registers the 'lewis2025' variant in the Si card.
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
P100K = dmt_expand('~/work/ccd_build/src/data/p100K_table.csv')
T = np.loadtxt(P100K, delimiter=',')
lew = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))['lewis2025_pn']['163K']
LE = np.array([r['E_eV'] for r in lew]); L1 = np.array([r['p1'] for r in lew]); L2 = np.array([r['p2'] for r in lew])
s = L1 + L2; L1, L2 = L1 / s, L2 / s                         # normalise (p1 + p2 = 1 within the extraction precision)
out = T.copy()
K = T.shape[1] - 1
for i, E in enumerate(T[:, 0]):
    if E < 1.2:
        continue
    if E <= LE[-1]:
        p1 = 1.0 if E <= LE[0] else float(np.interp(E, LE, L1)); p2 = 0.0 if E <= LE[0] else float(np.interp(E, LE, L2))
        row = np.zeros(K); row[0], row[1] = p1, p2
    elif E < 10.0:
        w = (E - LE[-1]) / (10.0 - LE[-1])
        lrow = np.zeros(K); lrow[0], lrow[1] = L1[-1], L2[-1]
        prow = T[i, 1:] / max(T[i, 1:].sum(), 1e-12)
        row = (1 - w) * lrow + w * prow
    else:
        continue
    out[i, 1:] = row
dst = os.path.join(ROOT, 'data', 'si_ionization', 'p100K_lewis2025.csv')
np.savetxt(dst, out, delimiter=',', fmt='%.6g')
card = os.path.join(ROOT, 'integrations', 'ccdarksens', 'materials', 'Si_dmchain.json')
c = json.load(open(card))
c['ionization']['variants']['lewis2025'] = dict(
    table_csv='../../../data/si_ionization/p100K_lewis2025.csv', pair_energy_eV=3.8,
    source='p100K with 3.3-10 eV replaced by the measured p1/p2 of Lewis et al. 2025 (163 K, arXiv:2410.13033); src/analysis/si_table_lewis.py')
json.dump(c, open(card, 'w'), indent=1)
n = np.arange(1, K + 1)
for E in (4.0, 4.8, 5.6, 6.9, 7.8, 9.0, 12.0):
    j = int(np.argmin(abs(T[:, 0] - E)))
    print(f'E {T[j,0]:5.2f}  <n> p100K {(T[j,1:]*n).sum()/max(T[j,1:].sum(),1e-12):.3f}  lewis2025 {(out[j,1:]*n).sum()/max(out[j,1:].sum(),1e-12):.3f}')
