"""Gate for the N28 full-band walk mesh (2026-12-18, doc sec. 8o): opens only if the walk is not converged at N24.

Compares the walk correction c_N = eps150(step 5) - eps150(cascade) of fb_walk_ladder_N24{TAG}.json and _N20{TAG}.json (both with
the heavy DM first pair at 150 eV). The cascade reference is the same chain at both meshes, so c_N carries the mesh dependence;
its MC error is the quadrature of the two step-5 errors. Opens (writes $DMT_WORK/fullband/N28_go) when
|c_24 - c_20| > NSIG x sigma; otherwise removes any stale flag. Decision + numbers: data/si_ionization/walkmesh_gate.json.
Exit 0 on either decision; non-zero only when an input is missing (a real failure).
Usage: DMT_ABINITIO=1 python walkmesh_gate.py [nsig=2]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

if __name__ == '__main__':
    nsig = float(next((t.split('=')[1] for t in sys.argv[1:] if t.startswith('nsig=')), 2.0))
    import abinitio_switch as AB
    tag = AB.TAG
    L = {}
    for N in (20, 24):
        r = json.load(open(os.path.join(ROOT, 'data', 'si_ionization', f'fb_walk_ladder_N{N}{tag}.json')))['results']
        assert r['5'].get('first150') == 'heavy' and r['cascade'].get('first150') == 'heavy', f'N{N}: old (optical150) ladder'
        L[N] = dict(walk=r['5']['eps150'], walk_err=r['5']['eps150_err'], cascade=r['cascade']['eps150'],
                    corr=r['5']['eps150'] - r['cascade']['eps150'], F_walk=r['5']['F150'])
    d = L[24]['corr'] - L[20]['corr']; s = (L[24]['walk_err'] ** 2 + L[20]['walk_err'] ** 2) ** 0.5
    go = abs(d) > nsig * s
    flag = dmt_expand('$DMT_WORK/fullband/N28_go')
    if go:
        open(flag, 'w').write(f'd_corr {d:+.4f} > {nsig} x {s:.4f}\n')
    elif os.path.exists(flag):
        os.remove(flag)
    out = dict(ladders=L, d_corr=d, sigma=s, nsig=nsig, open=go, flag=flag,
               note='walk correction eps150(step 5) - eps150(cascade); N28 runs only if open')
    json.dump(out, open(os.path.join(ROOT, 'data', 'si_ionization', 'walkmesh_gate.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))
