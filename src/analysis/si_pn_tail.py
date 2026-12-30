"""High-statistics near-threshold tail of the bulk p_n(E): P(n>=2) and P(n>=3) where they are 1e-5..1e-1.

The production tables (pn_135K_abinitio, 3000-6000 events per energy) resolve P(n>=2) only down to ~3e-4, but the 2- and 3-electron
dark-matter bins are driven by exactly this tail (and RK puts 3-30x more probability there). Plain Monte Carlo with many events:
no importance sampling, so the estimate is unbiased and the error is binomial.
Usage: DMT_ABINITIO=1 python src/analysis/si_pn_tail.py first=heavy events=200000 [T=135]   (gap chain via DMT_EG_NSIGMA)
Output: data/si_ionization/abinitio/pn_tail_{T}K_{first}{tag}.json
"""
import json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [HERE, os.path.join(ROOT, 'src')]
D = dict(T=135.0, events=200000, first='heavy', chunk=20000)
for a in sys.argv[1:]:
    k, v = a.split('='); D[k] = type(D[k])(v)
EGRID = [2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0]


def main():
    from si_cascade_setup import Setup
    ns = float(os.environ.get('DMT_EG_NSIGMA', '0')); tag = '' if ns == 0 else ('_p1' if ns > 0 else '_m1')
    import abinitio_switch as AB
    tag += AB.XSUF + __import__('opt_suffix').opt_suffix() + __import__('opt_suffix').ext_suffix()   # chain tags ('' for central)
    S = Setup(); rows = []
    for i, E in enumerate(EGRID):
        mc = S.build(D['T'], variant='all_XW', first=D['first'], seed=1000 + i)
        t = time.time(); cnt = np.zeros(8, np.int64); N = 0
        while N < D['events']:
            n = np.asarray(mc.pairs(E, D['chunk']), int); N += len(n)
            cnt += np.bincount(np.clip(n, 0, 7), minlength=8)
        g = {k: int(cnt[k:].sum()) for k in (2, 3, 4)}
        r = dict(E=E, events=int(N), counts=cnt.tolist(), mean=float((np.arange(8) * cnt).sum() / N))
        for k, c in g.items():
            p = c / N; r[f'P_ge{k}'] = p
            r[f'P_ge{k}_err'] = float(np.sqrt(p * (1 - p) / N)) if c > 0 else None
            r[f'P_ge{k}_ul90'] = float(2.303 / N) if c == 0 else None          # 90% CL upper limit for zero counts
        rows.append(r)
        print(f"E {E:4.1f}  N {N}  P(n>=2) {r['P_ge2']:.3e}  P(n>=3) {r['P_ge3']:.3e}  ({time.time() - t:.0f}s)", flush=True)
    out = dict(note=__doc__.split('\n')[0], T=D['T'], first=D['first'], eg_nsigma=ns, rows=rows)
    f = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio', f"pn_tail_{int(D['T'])}K_{D['first']}{tag}.json")
    json.dump(out, open(f, 'w'), indent=1); print('wrote', f)


if __name__ == '__main__':
    main()
