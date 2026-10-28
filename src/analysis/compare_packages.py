"""Rate ratios between two material response packages (same material): total rate and the rate in the first 1 / 3 eV above the gap,
heavy and light mediator, several masses. Used for the queue-5b checks (Si tetrahedron vs eta -> 0; SrCd2Sb2 k-point convergence).
Usage: python compare_packages.py LABEL PKG_A PKG_B [GAP]  ->  data/benchmarks/compare_<LABEL>.json  (ratios B / A)
"""
import json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.join(ROOT, 'integrations', 'ccdarksens', 'python')]
from dmtargets.material_response import MaterialResponse
from ccdarkphys.elf.entry import compute_dRdE
HALO = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)

label, a, b = sys.argv[1:4]
gap = float(sys.argv[4]) if len(sys.argv) > 4 else MaterialResponse.load(a).E_gap_eV
mat = MaterialResponse.load(a).material
out = dict(A=a, B=b, gap_eV=gap, ratios={})
for med in ('heavy', 'light'):
    for M in (0.7, 1, 2, 5, 10, 100):
        r = []
        for p in (a, b):
            d = compute_dRdE(mat, med, M * 1e6, 1.0, HALO, elf_h5=p, band_gap_eV=gap)
            E, R = np.asarray(d['E_eV']), np.asarray(d['dRdE_kg_year_eV'])
            r.append([float(np.trapezoid(R * (E < gap + w), E)) for w in (1.0, 3.0, 1e9)])
        out['ratios'][f'{med}|{M}MeV'] = {k: (r[1][i] / r[0][i] if r[0][i] > 0 else None) for i, k in enumerate(('first_1eV', 'first_3eV', 'total'))}
        print(med, M, {k: round(v, 3) if v else v for k, v in out['ratios'][f'{med}|{M}MeV'].items()}, flush=True)
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', f'compare_{label}.json'), 'w'), indent=1)
