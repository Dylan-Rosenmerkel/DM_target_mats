"""R1 check 1: static lattice of the r2SCAN-trained ML potential (MACE-MATPES-r2SCAN-0) vs experiment and vs our r2SCAN/PBEsol DFT
(autorelax validation), with and without the zero-point + 300 K expansion from R2. Run in the 'mlip' env.
Output: data/benchmarks/mlip_lattice_check.json"""
import json, os, sys, warnings
import numpy as np
warnings.filterwarnings('ignore')
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
from dftkit.thermal_lattice import structure, calculator, static_minimum

EXPT = {'Si': {'a': 5.431}, 'GaAs': {'a': 5.653}, 'Ge': {'a': 5.658}, 'SrCd2Sb2': {'a': 4.704, 'c': 7.822}, 'SrSn2As2': {'a': 4.2040, 'c': 26.7279}}
calc = calculator('mace-matpes-r2scan-0')
out = {}
for m, ex in EXPT.items():
    at, kind, _ = structure(m)
    st = static_minimum(at, calc)
    cp = st.cell.cellpar()
    if kind == 'cubic':
        res = {'a': float(cp[0] * 2 ** 0.5)}
    else:
        res = {'a': float(cp[0]), 'c': float(cp[2])}
    tl = os.path.join(ROOT, 'data', 'benchmarks', f'thermal_lattice_{m}.json')
    shift = json.load(open(tl))['results'].get('300K') if os.path.exists(tl) else None
    row = dict(static=res, err_static_pct={k: 100 * (res[k] / ex[k] - 1) for k in ex})
    if shift:
        sh = {'a': shift['da_over_a_pct'], 'c': shift.get('dc_over_c_pct', shift['da_over_a_pct'])}
        row['err_300K_pct'] = {k: 100 * (res[k] * (1 + sh[k] / 100) / ex[k] - 1) for k in ex}
    out[m] = row
    print(m, json.dumps(row), flush=True)
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'mlip_lattice_check.json'), 'w'), indent=1)
