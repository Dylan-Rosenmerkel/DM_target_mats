"""Band-gap narrowing beyond RPA: static local-field (exchange-hole) factor in the electron-gas screening, 135 K, the default
model otherwise (DFT eps_M(q) + Bloch form factors). LFC = 1: Hubbard G(q) for 12 electron species (spin x valley); LFC = 2:
bracket for the correlation part. Writes results/bgn_rpa_lfc{1,2}.json in the format of bgn_rpa.json (for predict_cce
BGN_JSON=...). Usage: python bgn/bgn_lfc.py LFC"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run_bgn as R
import bgn_rpa as B
f = float(sys.argv[1]); B.LFC_FACTOR = f
T = 135.0; t0 = time.time()
n, _, _ = R.hm.electron_gas(R.NS, T)
ref = {round(np.log10(r['N']), 4): r for r in json.load(open(os.path.join(R.RES, 'bgn_rpa.json')))['T']['135']}
rows = []
for i, N in enumerate(R.NS):
    r = R.terms(float(n[i]), T, 'dft', True); r['N'] = float(N)
    d0 = ref[round(np.log10(N), 4)]['dEg']
    rows.append(r)
    print(f"LFC {f:g} N {N:.2e} n {n[i]:.2e}: dEg {1e3 * r['dEg']:7.2f} meV (RPA {1e3 * d0:7.2f})  t {time.time() - t0:.0f}s", flush=True)
    json.dump(dict(model=f'RPA + Hubbard local-field factor x {f:g} (bgn/bgn_lfc.py)', N=R.NS.tolist(), T={'135': rows}),
              open(os.path.join(R.RES, f'bgn_rpa_lfc{f:g}.json'), 'w'), indent=1)
