"""Production scan of the 2D charge-cloud simulation (cloud_sim.py): Fe-55 pair cloud (1576 pairs, scale 1) against the linear
limit (scale 1e-6) at each depth z0 and initial cloud size sigma0. The ratio collected(cloud)/collected(linear) is the
cloud correction to the 1D collection curve; it is applied to the default curve and written for the fold:
    python run_scan.py  -> results/cloud_*.json, cloud_scan.json, ../fe55fold/curves_cloud.npz"""
import json, os, subprocess, sys
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
Z0 = (0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 3.8)
SIG = (0.03, 0.1, 0.2)
SC = (1.0, 1e-6)


def fn(z, s, c):
    return os.path.join(HERE, 'results', f'cloud_{z:.3f}_{s:.3f}_{c:g}.json')


def job(a):
    z, s, c = a
    if not os.path.exists(fn(z, s, c)):
        subprocess.run([sys.executable, os.path.join(HERE, 'cloud_sim.py'), str(z), str(s), str(c)], stdout=subprocess.DEVNULL)
    return a, os.path.exists(fn(z, s, c))


if __name__ == '__main__':
    tasks = [(z, s, c) for s in SIG for z in Z0 for c in SC]
    with Pool(int(os.environ.get('NPROC', '4'))) as P:
        done = P.map(job, tasks, chunksize=1)
    print('failed:', [a for a, ok in done if not ok])
    out = {}
    for s in SIG:
        rows = []
        for z in Z0:
            if os.path.exists(fn(z, s, 1.0)) and os.path.exists(fn(z, s, 1e-6)):
                a, b = json.load(open(fn(z, s, 1.0))), json.load(open(fn(z, s, 1e-6)))
                rows.append(dict(z0=z, cloud=a['collected'], linear=b['collected'], cce_1d=b['cce_1d'],
                                 ratio=a['collected'] / max(b['collected'], 1e-12)))
        out[f'{s:.3f}'] = rows
        for r in rows:
            print(f"sigma {s:.2f} z0 {r['z0']:.2f}: cloud {r['cloud']:.5f} linear {r['linear']:.5f} 1D {r['cce_1d']:.5f} ratio {r['ratio']:.5f}")
    json.dump(out, open(os.path.join(HERE, 'results', 'cloud_scan.json'), 'w'), indent=1)
    C = np.load(os.path.join(TOP, 'fe55fold', 'curves_default.npz'))
    z = C['z_um']; ph0 = np.maximum.accumulate(np.clip(C['phi'][0], 0, 1))
    names, phis = ['default (linear, no cloud)'], [ph0]
    for s, rows in out.items():
        zz = np.array([r['z0'] for r in rows]); rr = np.array([r['ratio'] for r in rows])
        phis.append(np.maximum.accumulate(np.clip(ph0 * np.interp(z, zz, rr, left=rr[0], right=1.0), 0, 1)))
        names.append(f'charge cloud sigma0 {float(s):.2f} um')
    np.savez(os.path.join(TOP, 'fe55fold', 'curves_cloud.npz'), z_um=z, names=np.array(names), phi=np.array(phis))
    for nme, v in zip(names, phis):
        print(f'{nme:34s}', '/'.join(f'{np.interp(q, v, z):.3f}' for q in (0.1, 0.5, 0.9)))
