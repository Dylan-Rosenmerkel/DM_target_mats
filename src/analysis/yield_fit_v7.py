"""Charge-yield model, round 7 (near-gap yield; docs/theory/yield_model_next.md, steps 1-2).
Round 6 (CascadeELF, effective-mass carriers, one phonon constant D) was fitted to five high-energy pair energies only, and its Si
near-threshold check was against CCDarkSens' p100K table, itself a model fitted to Canfield's 300 K photon data. Lewis et al. 2025
(arXiv:2410.13033; data/benchmarks/si_yield_data.json) measured the pair-number probabilities at 3.3-7.75 eV at 163-233 K and find a
lower near-threshold yield than Canfield/p100K. Round 7 adds the momentum-conserving impact-ionization threshold of each material from
its own bands (dmtargets.ii_kspace; data/benchmarks/ii_<material>.json) and the Lewis data to the fit:

  A  random-k (round 6), D fitted to the 5 pair energies           -> reproduces round 6; Lewis residual = the current model's error
  B  momentum-conserving, D fitted to the 5 pair energies          -> what the physics alone does near threshold
  C  momentum-conserving, D fitted to pair energies + Lewis p2     -> the candidate new default
  D  random-k, D fitted to pair energies + Lewis p2                -> can the one constant absorb the discrepancy without the physics?

Objective: sum over materials of (ln(eps/eps_meas)/0.04)^2 (4% ~ the measured pair-energy spread) + sum over Lewis energies above
4.5 eV of ((p2 - p2_Lewis)/sigma)^2, sigma = max(half the 163-233 K spread, 0.03). Output: data/benchmarks/yield_fit_v7.json
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
import yield_fit_v4 as v4                                 # noqa: E402  (materials, packages, DOS loader)
from dmtargets.ionization import CascadeELF               # noqa: E402
from dmtargets.ii_kspace import load_factor               # noqa: E402

NEV = int(os.environ.get('N_EVENTS', 3000))
LEW = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))['lewis2025_pn']
LE = sorted({r['E_eV'] for rows in LEW.values() for r in rows if r['E_eV'] > 4.5})
P2L = {E: np.mean([r['p2'] for rows in LEW.values() for r in rows if r['E_eV'] == E]) for E in LE}
SIG = {E: max(0.5 * np.ptp([r['p2'] for rows in LEW.values() for r in rows if r['E_eV'] == E]), 0.03) for E in LE}


def factor(name):
    f = os.path.join(ROOT, 'data', 'benchmarks', f'ii_{name}.json')
    return load_factor(json.load(open(f))) if os.path.exists(f) else None


def mc(name, Dv, kc, seed=2):
    _, Eg, hw, _, rho, pk = v4.MATS[name]
    if name not in v4.CACHE:
        v4.CACHE[name] = (v4.MaterialResponse.load(pk), v4.load(name))
    m, d = v4.CACHE[name]
    return CascadeELF(m, d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, hw, Dv, d['V'], rho, seed=seed, effective_mass=True,
                      ii_factor=factor(name) if kc else None)


def eps(name, Dv, kc):
    Eg = v4.MATS[name][1]
    return mc(name, Dv, kc).mean_pair_energy(50.0 if Eg < 3 else 120.0, NEV)


def si_p2(Dv, kc):
    m = mc('Si', Dv, kc)
    return {E: float((m.pairs(E, NEV) == 2).mean()) for E in LE}


def chi2(Dv, names, kc, use_lewis):
    c = sum((np.log(eps(m, Dv, kc)[0] / v4.MATS[m][0]) / 0.04) ** 2 for m in names)
    if use_lewis:
        p = si_p2(Dv, kc)
        c += sum(((p[E] - P2L[E]) / SIG[E]) ** 2 for E in LE)
    return float(c)


def fit(names, kc, use_lewis, lo=1e8, hi=5e9, n=13):
    """Best D (log grid + parabolic refinement) and the posterior on the grid (item f): p(D) ~ exp(-chi2/2) with a flat prior in
    ln D, its 16/50/84% quantiles (interpolated on a fine log grid of the chi2 parabola in each interval) -> the yield uncertainty
    band replaces the leave-one-out variants."""
    g = np.geomspace(lo, hi, n)
    c = np.array([chi2(Dv, names, kc, use_lewis) for Dv in g])
    i = int(np.clip(np.argmin(c), 1, n - 2))
    x = np.log(g[i - 1:i + 2]); p = np.polyfit(x, c[i - 1:i + 2], 2)
    D = float(np.exp(-p[1] / (2 * p[0]))) if p[0] > 0 else float(g[i])
    lf = np.linspace(np.log(lo), np.log(hi), 2000)
    cf = np.interp(lf, np.log(g), c)
    post = np.exp(-0.5 * (cf - cf.min())); cdf = np.cumsum(post); cdf /= cdf[-1]
    q = {f'D{int(100 * a)}': float(np.exp(np.interp(a, cdf, lf))) for a in (0.16, 0.5, 0.84)}
    return D, dict(D_grid=g.tolist(), chi2=c.tolist(), chi2_min=float(c.min()), **q)


def summary(D, names, kc):
    per = {m: dict(zip(('eps', 'fano'), map(float, eps(m, D, kc))), measured=v4.MATS[m][0]) for m in names}
    for m in per:
        per[m]['err_pct'] = 100 * (per[m]['eps'] / per[m]['measured'] - 1)
    p2 = si_p2(D, kc)
    msi = mc('Si', D, kc)
    nn = msi.pairs(150.0, NEV)
    return dict(D_eV_cm=D, per_material=per, rms_eps_pct=float(np.sqrt(np.mean([v['err_pct'] ** 2 for v in per.values()]))),
                si_p2_vs_lewis={f'{E:g}': [p2[E], float(P2L[E]), float(SIG[E])] for E in LE},
                si_p2_chi2=float(sum(((p2[E] - P2L[E]) / SIG[E]) ** 2 for E in LE)),
                si_150eV=dict(eps=float(150.0 / nn.mean()), fano=float(nn.var() / nn.mean())))


if __name__ == '__main__':
    names = [m for m in v4.MATS if os.path.exists(v4.MATS[m][5])]
    have_kc = [m for m in names if factor(m) is not None]
    res = dict(materials=names, momentum_conserving_factors=have_kc, lewis_E_eV=LE, lewis_p2=[float(P2L[E]) for E in LE])
    runs = {'A_randomk_eps': (False, False), 'D_randomk_eps_lewis': (False, True)}
    if set(have_kc) == set(names):
        runs.update({'B_kc_eps': (True, False), 'C_kc_eps_lewis': (True, True)})
    for tag, (kc, ul) in runs.items():
        D, post = fit(names, kc, ul)
        res[tag] = summary(D, names, kc)
        res[tag]['posterior'] = post
        res[tag]['uncertainty_variants_D'] = [post['D16'], post['D84']]   # -> spec ionization.calibration.loo replacement
        print(tag, json.dumps({k: v for k, v in res[tag].items() if k != 'per_material'})[:600], flush=True)
        json.dump(res, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_fit_v7.json'), 'w'), indent=1)
