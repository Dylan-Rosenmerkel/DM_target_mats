"""Ratio of two dmchain limits.json files (B / A) for every common analysis|mediator|variant at a few masses.
Usage: python compare_limits.py LABEL A/limits.json B/limits.json  ->  data/benchmarks/compare_limits_<LABEL>.json"""
import json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
label, a, b = sys.argv[1:4]
A, B = json.load(open(a))['limits'], json.load(open(b))['limits']
out = {}
for k in sorted(set(A) & set(B)):
    if A[k] and B[k]:
        f = lambda v, M: np.interp(M, v['mchi_MeV'], v['sigma_UL_cm2'])
        out[k] = {f'{M:g}MeV': float(f(B[k], M) / f(A[k], M)) for M in (0.7, 1, 2, 5, 10, 100)}
        print(k, {m: round(v, 2) for m, v in out[k].items()}, flush=True)
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', f'compare_limits_{label}.json'), 'w'), indent=1)
