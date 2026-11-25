"""Si-only calibration of the near-threshold yield (user 2026-11-25: "just focus on silicon for now").
For each model variant of yield_variants.py (photon first pair where it applies), fit the one constant D to silicon's own data:
  * Lewis 2025 p2 at 4.78-7.76 eV (mean of 163-233 K; sigma = max(half the temperature spread, 0.03));
  * the Skipper-CCD pair energy, eps = 3.73 +- 0.04 eV (Rodrigues 3.749 at 5.9 keV / Botti 3.71 +- 0.08 at 99-150 eV, 123-130 K), at 150 eV;
  * the Fano factor 0.119 +- 0.010 (Rodrigues; the cascade's high-E Fano at 150 eV).
chi2 on a log grid of D, best D (parabolic refinement), posterior quantiles D16/50/84, and the residuals at the best D. The variant with
the lowest chi2 that also keeps eps and Fano within errors is the candidate new Si model. Output: data/benchmarks/yield_fit_si.json
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from yield_variants import si_builders                 # noqa: E402

NEV = int(os.environ.get('N_EVENTS', 3000))
EPS, EPS_ERR, FANO, FANO_ERR = 3.73, 0.04, 0.119, 0.010
lew = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))['lewis2025_pn']
LE = sorted({r['E_eV'] for rows in lew.values() for r in rows if r['E_eV'] > 4.5})
P2 = {e: np.mean([r['p2'] for rows in lew.values() for r in rows if r['E_eV'] == e]) for e in LE}
SG = {e: max(0.5 * np.ptp([r['p2'] for rows in lew.values() for r in rows if r['E_eV'] == e]), 0.03) for e in LE}


def evaluate(mc):
    p2 = {e: float((mc.pairs(e, NEV) == 2).mean()) for e in LE}
    n = mc.pairs(150.0, NEV)
    eps, fano = 150.0 / n.mean(), n.var() / n.mean()
    terms = dict(p2=sum(((p2[e] - P2[e]) / SG[e]) ** 2 for e in LE), eps=((eps - EPS) / EPS_ERR) ** 2, fano=((fano - FANO) / FANO_ERR) ** 2)
    return dict(p2=p2, eps=float(eps), fano=float(fano), chi2=float(sum(terms.values())), terms={k: float(v) for k, v in terms.items()})


if __name__ == '__main__':
    B = si_builders()
    only = sys.argv[1:] or [k for k in B if 'dm_' not in k]          # DM first pairs are not photon data: not fitted
    out = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_fit_si.json'))) if os.path.exists(
        os.path.join(ROOT, 'data', 'benchmarks', 'yield_fit_si.json')) else {}
    out['data'] = dict(lewis_E=LE, lewis_p2=[float(P2[e]) for e in LE], sigma=[float(SG[e]) for e in LE], eps=EPS, fano=FANO)
    for name in only:
        g = np.geomspace(2e8, 4e9, 11)
        res = [evaluate(B[name](Dv)) for Dv in g]
        c = np.array([r['chi2'] for r in res])
        i = int(np.clip(np.argmin(c), 1, len(g) - 2))
        x = np.log(g[i - 1:i + 2]); p = np.polyfit(x, c[i - 1:i + 2], 2)
        Dbest = float(np.exp(-p[1] / (2 * p[0]))) if p[0] > 0 else float(g[i])
        best = evaluate(B[name](Dbest))
        lf = np.linspace(np.log(g[0]), np.log(g[-1]), 2000); cf = np.interp(lf, np.log(g), c)
        post = np.exp(-0.5 * (cf - cf.min())); cdf = np.cumsum(post); cdf /= cdf[-1]
        q = {f'D{int(100 * a)}': float(np.exp(np.interp(a, cdf, lf))) for a in (0.16, 0.5, 0.84)}
        out[name] = dict(D_best=Dbest, best=best, chi2_grid=c.tolist(), D_grid=g.tolist(), **q)
        print(f'{name:16s} D {Dbest:.3g}  chi2 {best["chi2"]:.1f} (p2 {best["terms"]["p2"]:.1f}, eps {best["terms"]["eps"]:.1f}, '
              f'fano {best["terms"]["fano"]:.1f})  eps {best["eps"]:.3f}  fano {best["fano"]:.3f}  p2 {[round(best["p2"][e], 3) for e in LE]}',
              flush=True)
        json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_fit_si.json'), 'w'), indent=1)
