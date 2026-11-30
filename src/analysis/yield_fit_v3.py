"""Charge-yield model, third round (plan item Y5): add a near-threshold constraint to the fit.

Round 2 (yield_fit_v2.py) fitted only the mean pair energies at 50-120 eV, which leaves the low-energy onset (the probability of a second
electron for 1-4 eV deposits) unconstrained; for SrCd2Sb2 the two cascade models then differ by ~100x in P(n>=2 | 3 eV) and the 1 MeV
limits by up to ~200x. The one near-threshold dataset available offline is Si: CCDarkSens' p100K table (Ramanathan & Kurinsky 2020,
built on measured photon quantum yields). Objective, per parameter set:
    rms over [log(eps_model/eps_meas) for Si, Ge, GaAs, C, CdTe] + [log((<n>-1+f)/(<n>_p100K-1+f)) for Si at E_NT]   (f = 0.02)
Both models ('const', 'rk'), joint fit + leave-one-out on the five pair energies (the Si near-threshold term always kept), then the
SrCd2Sb2 near-threshold yield P(n>=2 | E) for E = 1.5-5 eV and its eps, for every fitted parameter set.
Output: data/benchmarks/yield_fit_v3.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
sys.path.insert(0, os.path.dirname(__file__))
from yield_fit_v2 import MATS, load, model, eps

E_NT = [3.5, 4.0, 4.5, 5.0, 6.0, 8.0, 10.0]
FLOOR = 0.02
P100K = dmt_expand('~/work/ccd_build/src/data/p100K_table.csv')
GRIDS = {'const': (np.geomspace(0.5, 100, 12), np.arange(1.0, 3.01, 0.2)),
         'rk': (np.geomspace(1e2, 1e9, 18), np.arange(1.0, 2.61, 0.2))}


def si_reference():
    T = np.loadtxt(P100K, delimiter=',')
    n = (T[:, 1:] * np.arange(1, T.shape[1])).sum(1) / np.maximum(T[:, 1:].sum(1), 1e-12)
    return {e: float(np.interp(e, T[:, 0], n)) for e in E_NT}


def resid(kind, D, names, p, q, nref, n_ev=800):
    r = [np.log(eps(kind, D[m], MATS[m][1], MATS[m][2], p, q, n_ev)[0] / MATS[m][0]) for m in names]
    mc = model(kind, D['Si'], MATS['Si'][1], MATS['Si'][2], p, q)
    for e in E_NT:
        r.append(np.log((mc.pairs(e, n_ev).mean() - 1 + FLOOR) / (nref[e] - 1 + FLOOR)))
    return np.array(r)


def fit(kind, D, names, nref):
    pg, qg = GRIDS[kind]
    best = (None, None, np.inf)
    for q in qg:
        for p in pg:
            rms = float(np.sqrt(np.mean(resid(kind, D, names, p, q, nref) ** 2)))
            if rms < best[2]:
                best = (float(p), float(q), rms)
    return best


def near_threshold(kind, d, Eg, hw, p, q, Es=(1.5, 2.0, 2.5, 3.0, 3.6, 5.0), n=3000):
    mc = model(kind, d, Eg, hw, p, q)
    return {f'{e:g}eV': float((mc.pairs(e, n) >= 2).mean()) for e in Es}


if __name__ == '__main__':
    D = {m: load(m) for m in MATS}
    T = load('SrCd2Sb2')
    nref = si_reference()
    out = {'si_p100K_mean_n': nref, 'objective': 'rms of 5 log pair-energy residuals + 7 Si near-threshold log excess-yield residuals'}
    for kind in ('const', 'rk'):
        p, q, rms = fit(kind, D, list(MATS), nref)
        res = dict(param=p, Eth_over_Eg=q, rms=rms,
                   si_near_threshold={f'{e:g}eV': [float(model(kind, D['Si'], 1.16, 0.063, p, q).pairs(e, 3000).mean()), nref[e]] for e in E_NT},
                   per_material={m: float(eps(kind, D[m], MATS[m][1], MATS[m][2], p, q, 3000)[0]) for m in MATS}, leave_one_out={})
        for m in MATS:
            if m == 'Si':
                continue                                              # Si also carries the near-threshold constraint: keep it
            pp, qq, _ = fit(kind, D, [x for x in MATS if x != m], nref)
            e = float(eps(kind, D[m], MATS[m][1], MATS[m][2], pp, qq, 3000)[0])
            res['leave_one_out'][m] = dict(param=pp, Eth_over_Eg=qq, error_pct=100 * (e / MATS[m][0] - 1),
                                           SrCd2Sb2_P2=near_threshold(kind, T, 0.63, 0.022, pp, qq))
            print(kind, m, res['leave_one_out'][m], flush=True)
        res['loo_rms_pct'] = float(np.sqrt(np.mean([v['error_pct'] ** 2 for v in res['leave_one_out'].values()])))
        e, f = eps(kind, T, 0.63, 0.022, p, q, 3000)
        res['SrCd2Sb2'] = dict(eps=float(e), fano=float(f), P2=near_threshold(kind, T, 0.63, 0.022, p, q))
        out[kind] = res
        print(kind, 'fit', p, q, 'rms', rms, 'LOO %', res['loo_rms_pct'], 'SrCd2Sb2', res['SrCd2Sb2'], flush=True)
        json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_fit_v3.json'), 'w'), indent=1)
