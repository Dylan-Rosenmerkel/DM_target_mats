"""Charge-yield model, round 5 (plan item Y7): round 4 (CascadeELF, first-principles ee rates) plus polar-optical (Froehlich) phonon
emission for the polar materials, with measured eps_inf, eps0, hbar w_LO (GaAs: 10.9, 12.9, 36 meV; CdTe: 7.1, 10.4, 21 meV; Si, Ge, C
nonpolar). Refit of the one deformation potential D, leave-one-out, Fano and Si near-threshold predictions as in round 4.
SrCd2Sb2: eps_inf = 12.2 from our RPA response (q -> 0, local fields; GaAs/CdTe/Si come out 5-16% below experiment), eps0 unknown: scanned
over eps0/eps_inf = 1.0 (no polar coupling), 1.2, 1.5, hbar w_LO = 22 meV.
Output: data/benchmarks/yield_fit_v5.json
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import yield_fit_v4 as v4
from dmtargets.ionization import CascadeELF

FROH = {'GaAs': dict(eps_inf=10.9, eps0=12.9, hw_LO_eV=0.036), 'CdTe': dict(eps_inf=7.1, eps0=10.4, hw_LO_eV=0.021)}
SCS_EPS_INF = 12.2
SCS_RATIO = float(os.environ.get('SCS_EPS0_RATIO', 1.2))


def mc(name, Dv, n_seed=2):
    if name == v4.TARGET[0]:
        _, Eg, hw, rho, pk = v4.TARGET
        fr = dict(eps_inf=SCS_EPS_INF, eps0=SCS_EPS_INF * SCS_RATIO, hw_LO_eV=0.022) if SCS_RATIO > 1.0 else None
    else:
        _, Eg, hw, _, rho, pk = v4.MATS[name]; fr = FROH.get(name)
    if name not in v4.CACHE:
        v4.CACHE[name] = (v4.MaterialResponse.load(pk), v4.load(name))
    m, d = v4.CACHE[name]
    return CascadeELF(m, d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, hw, Dv, d['V'], rho, seed=n_seed, frohlich=fr)


v4.mc = mc                                                       # round-4 machinery with the Froehlich-enabled cascade

if __name__ == '__main__':
    import runpy
    out_path = os.path.join(v4.ROOT, 'data', 'benchmarks', 'yield_fit_v4.json')
    keep = open(out_path).read() if os.path.exists(out_path) else None
    names = [m for m in v4.MATS if os.path.exists(v4.MATS[m][5])]
    res = {'materials': names, 'model': 'CascadeELF + Froehlich (polar materials)', 'frohlich': FROH,
           'own_D_eV_cm': {m: v4.own_D(m) for m in names}}
    Dj, rms = v4.fit_D(names)
    res['joint'] = dict(D_eV_cm=Dj, rms_log=rms, per_material={m: dict(zip(('eps', 'fano'), map(float, v4.eps(m, Dj, 3000))), measured_eps=v4.MATS[m][0]) for m in names})
    res['leave_one_out'] = {}
    for m in names:
        Dl, _ = v4.fit_D([x for x in names if x != m]); e = float(v4.eps(m, Dl, 3000)[0])
        res['leave_one_out'][m] = dict(D_eV_cm=Dl, error_pct=100 * (e / v4.MATS[m][0] - 1))
    res['loo_rms_pct'] = float(np.sqrt(np.mean([x['error_pct'] ** 2 for x in res['leave_one_out'].values()])))
    res['SrCd2Sb2_vs_eps0_ratio'] = {}
    for r in (1.0, 1.2, 1.5):
        SCS_RATIO = r; globals()['SCS_RATIO'] = r
        res['SrCd2Sb2_vs_eps0_ratio'][f'{r:g}'] = v4.target_summary(Dj)
        print('SCS eps0/eps_inf', r, res['SrCd2Sb2_vs_eps0_ratio'][f'{r:g}'], flush=True)
    print(json.dumps({k: v for k, v in res.items() if k != 'SrCd2Sb2_vs_eps0_ratio'}, indent=0)[:2000], flush=True)
    json.dump(res, open(os.path.join(v4.ROOT, 'data', 'benchmarks', 'yield_fit_v5.json'), 'w'), indent=1)
