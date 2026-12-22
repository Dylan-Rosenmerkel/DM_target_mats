"""How good are the quick rate estimates? Compares, for the materials with a full loss-function table in this repository,
  penn      optical loss function (q -> 0) of the same table, extended to finite q with the Penn algorithm (what an optics run gives)
  estimate  one-oscillator model from gap, density and structure only (no DFT)
with the full table. Writes data/rate_estimate_check.json: {material: {penn|estimate: {light|heavy: [ratio to full, one per mass]}}}. 1-2 min."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
from studio import dm, structures as S
LIB = {}
for r in json.load(open(os.path.join(HERE, 'library.json'))): LIB.setdefault(r['formula'], r)
PRJ = {r['name'].split()[0]: r for r in json.load(open(os.path.join(HERE, 'library.json'))) if r['id'].startswith('prj-')}
M = [3e6, 1e7, 3e7, 1e8, 1e9]; F = {'light': dm.form('millicharge', {}), 'heavy': dm.form('dark_photon', {'m_med': dm.INF})}; out = {'masses_eV': M, 'materials': {}}
only = sys.argv[1:]
for p in dm.packages():
    m = p['material']
    if p['id'].split('/')[-2] not in ('yieldcal', 'darkelf_recipe', 'darkelf_recipe_k8', 'tb09_k886_r2z_ecut100', 'densek_kp') and m != 'SrCd2As2': continue
    if only and m not in only: continue
    r = dm.load(p['id']); e = LIB.get(m) or PRJ.get(m)
    q = {'penn': dict(dm.penn(r['w0'], r['elf0'], r['gap']), density=r['density'])}
    if e: q['estimate'] = dm.from_structure(S.from_dict(e), r['gap'])
    out['materials'][m] = {k: {n: [round(dm.rate(v, x, f) / dm.rate(r, x, f), 3) for x in M] for n, f in F.items()} for k, v in q.items()}; print(m, r['gap'], out['materials'][m], flush=True)
fn = os.path.join(HERE, 'rate_estimate_check.json')
import fcntl
with open('/tmp/rate_check.lock', 'w') as l:
    fcntl.flock(l, fcntl.LOCK_EX); old = json.load(open(fn)) if os.path.exists(fn) else {'materials': {}}; out['materials'] = {**old['materials'], **out['materials']}; json.dump(out, open(fn, 'w'), indent=1)
