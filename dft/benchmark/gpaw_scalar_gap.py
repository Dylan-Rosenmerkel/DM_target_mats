"""GPAW scalar-relativistic (no SOC) gaps on the gap_benchmark edge k-set from existing bench_<MAT>_<xc>.gpw ground states,
for the QE-vs-GPAW r2SCAN comparison (qe_r2scan_gap.py).  Usage: gpaw python gpaw_scalar_gap.py MATERIAL  -> gpaw_scalar_<MAT>.json
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
from gap_benchmark import MATERIALS
from gpaw.mpi import world
from dftkit.gpaw_gap import soc_gap
name = sys.argv[1]; pts = MATERIALS[name][3]
labels = list(pts.keys()); ks = np.array(list(pts.values()), float)
res = dict(material=name, labels=labels)
for xc in ('pbe', 'r2scan'):
    r = soc_gap(f'bench_{name}_{xc}.gpw', ks, labels, soc=False, txt=f'scalar_{name}_{xc}.txt')
    res[xc] = dict(gap=r['indirect'], vbm_at=r['vbm_at'], cbm_at=r['cbm_at'], vb=r['vb'], cb=r['cb'])
    if world.rank == 0:
        print(f'{name} GPAW {xc} (no SOC): gap {1e3 * r["indirect"]:.0f} meV (VBM {r["vbm_at"]}, CBM {r["cbm_at"]})', flush=True)
if world.rank == 0:
    json.dump(res, open(f'gpaw_scalar_{name}.json', 'w'), indent=1)
