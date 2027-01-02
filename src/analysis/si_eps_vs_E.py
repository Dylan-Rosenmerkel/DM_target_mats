"""Mean pair energy eps(E) = E/<n> and Fano factor F(E) = var(n)/<n> of the bulk ab initio cascade, 20 eV - 1 keV.

For the like-to-like comparison with skipper-CCD bulk measurements (Rodrigues 2020, 5.9 keV, 123 K; Botti 2022, 99-150 eV, 130 K).
Chain: si_cascade_setup.Setup (ab initio switch on), variant all_XW, heavy-mediator DM first pair (irrelevant above ~50 eV).
The gap chain is selected outside with DMT_EG_NSIGMA (each value is its own process, own tables).
Also gives the asymptotic (differential) eps from the slope of <n>(E) between 150 and 1000 eV.
Usage: DMT_ABINITIO=1 python src/analysis/si_eps_vs_E.py T=135 events=1500 jobs=4
Output: data/si_ionization/abinitio/eps_vs_E_{T}K{tag}.json (tag: _p1/_m1 from DMT_EG_NSIGMA, then the chain XSUF, then _noexch)
"""
import json, os, sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [HERE, os.path.join(ROOT, 'src')]
D = dict(T=135.0, events=1500, jobs=4, first='heavy')
for a in sys.argv[1:]:
    k, v = a.split('='); D[k] = type(D[k])(v)
EGRID = [20., 30., 50., 75., 100., 150., 250., 400., 600., 1000.] + ([2000., 5900.] if os.environ.get('DMT_EPS_KEV') == '1' else [])


def task(args):
    E, seed = args
    from si_cascade_setup import Setup
    mc = Setup().build(D['T'], variant='all_XW', first=D['first'], seed=seed)
    ev = D['events'] if E <= 250 else max(400, int(D['events'] * 250 / E))
    n = np.asarray(mc.pairs(E, ev), float)
    return dict(E=E, events=int(len(n)), mean=float(n.mean()), var=float(n.var(ddof=1)), sem=float(n.std(ddof=1) / np.sqrt(len(n))))


def main():
    import abinitio_switch as AB
    ns = float(os.environ.get('DMT_EG_NSIGMA', '0'))
    tag = ('' if ns == 0 else ('_p1' if ns > 0 else '_m1')) + AB.XSUF + ('_noexch' if os.environ.get('DMT_IIEXCH', '1') in ('0', '') else '') + __import__('opt_suffix').opt_suffix()
    from si_cascade_setup import CASC_EXT
    tag += ('_x' + '-'.join(CASC_EXT)) if CASC_EXT else ''
    with ProcessPoolExecutor(D['jobs']) as ex:
        rows = list(ex.map(task, [(E, 100 + i) for i, E in enumerate(EGRID)]))
    for r in rows:
        r['eps'] = r['E'] / r['mean']; r['eps_err'] = r['E'] * r['sem'] / r['mean'] ** 2; r['fano'] = r['var'] / r['mean']
        print(f"E {r['E']:7.1f}  <n> {r['mean']:8.3f}  eps {r['eps']:.4f}+-{r['eps_err']:.4f}  F {r['fano']:.3f}", flush=True)
    hi = [r for r in rows if r['E'] >= 150]
    x = np.array([r['E'] for r in hi]); y = np.array([r['mean'] for r in hi]); w = 1 / np.array([r['sem'] for r in hi]) ** 2
    A = np.vstack([x, np.ones_like(x)]).T; C = np.linalg.inv(A.T @ (A * w[:, None])); b = C @ (A.T @ (w * y))
    eps_inf = 1 / b[0]; eps_inf_err = np.sqrt(C[0, 0]) / b[0] ** 2
    print(f'differential eps (150-1000 eV) {eps_inf:.4f} +- {eps_inf_err:.4f}; offset {b[1]:.3f} pairs')
    out = dict(note=__doc__.split('\n')[0], T=D['T'], first=D['first'], eg_nsigma=ns, rows=rows,
               eps_inf=float(eps_inf), eps_inf_err=float(eps_inf_err), offset_pairs=float(b[1]))
    f = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio', f"eps_vs_E_{int(D['T'])}K{tag}.json")
    json.dump(out, open(f, 'w'), indent=1); print('wrote', f)


if __name__ == '__main__':
    main()
