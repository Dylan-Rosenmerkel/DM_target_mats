"""Charge-yield model, round 6 (plan item Y8): round 4 (CascadeELF, first-principles ee rates) with effective-mass carriers: the
energy-dependent density-of-states mass of each carrier's own band, m(E) = (6 pi^2 N(E))^(2/3)/(2E) from the material's DOS (electrons
and holes separately), in the ionization kinematics and rate. Refit of D; question: does the factor-2.5 spread of the per-material D
(rounds 4-5, free-electron carriers) shrink, and does the leave-one-out error drop below 6.4%?
Output: data/benchmarks/yield_fit_v6.json
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import yield_fit_v4 as v4
from dmtargets.ionization import CascadeELF


def mc(name, Dv, n_seed=2):
    if name == v4.TARGET[0]:
        _, Eg, hw, rho, pk = v4.TARGET
    else:
        _, Eg, hw, _, rho, pk = v4.MATS[name]
    if name not in v4.CACHE:
        v4.CACHE[name] = (v4.MaterialResponse.load(pk), v4.load(name))
    m, d = v4.CACHE[name]
    return CascadeELF(m, d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, hw, Dv, d['V'], rho, seed=n_seed, effective_mass=True)


v4.mc = mc

if __name__ == '__main__':
    names = [m for m in v4.MATS if os.path.exists(v4.MATS[m][5])]
    res = {'materials': names, 'model': 'CascadeELF with DOS effective-mass carriers', 'own_D_eV_cm': {m: v4.own_D(m) for m in names}}
    print('own D', res['own_D_eV_cm'], flush=True)
    Dj, rms = v4.fit_D(names)
    T = np.loadtxt(v4.P100K, delimiter=',')
    nref = (T[:, 1:] * np.arange(1, T.shape[1])).sum(1) / np.maximum(T[:, 1:].sum(1), 1e-12)
    msi = mc('Si', Dj)
    res['joint'] = dict(D_eV_cm=Dj, rms_log=rms,
                        per_material={m: dict(zip(('eps', 'fano'), map(float, v4.eps(m, Dj, 3000))), measured_eps=v4.MATS[m][0]) for m in names},
                        si_near_threshold={f'{E:g}eV': [float(msi.pairs(E, 3000).mean()), float(np.interp(E, T[:, 0], nref))] for E in v4.E_NT},
                        SrCd2Sb2=v4.target_summary(Dj))
    res['leave_one_out'] = {}
    for m in names:
        Dl, _ = v4.fit_D([x for x in names if x != m]); e = float(v4.eps(m, Dl, 3000)[0])
        res['leave_one_out'][m] = dict(D_eV_cm=Dl, error_pct=100 * (e / v4.MATS[m][0] - 1), SrCd2Sb2=v4.target_summary(Dl))
        print('LOO', m, res['leave_one_out'][m]['error_pct'], flush=True)
    res['loo_rms_pct'] = float(np.sqrt(np.mean([x['error_pct'] ** 2 for x in res['leave_one_out'].values()])))
    print(json.dumps({k: v for k, v in res.items() if k != 'leave_one_out'}, indent=0)[:2500], flush=True)
    json.dump(res, open(os.path.join(v4.ROOT, 'data', 'benchmarks', 'yield_fit_v6.json'), 'w'), indent=1)
