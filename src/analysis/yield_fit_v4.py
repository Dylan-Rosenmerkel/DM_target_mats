"""Charge-yield model, round 4 (plan item Y6): first-principles electron-electron rates from each material's own loss function
(dmtargets.ionization.CascadeELF, dielectric formalism), one physical parameter left: the optical-phonon deformation potential D.

Steps: (1) per material, the D that reproduces its measured pair energy (bisection); (2) one joint D for all five (log rms);
(3) leave-one-out; (4) the Si near-threshold yield (p100K, 3.5-10 eV) and the Fano factors as PREDICTIONS (not fitted);
(5) SrCd2Sb2 pair energy, Fano and P(n>=2 | E) at the joint D and the leave-one-out D's.
Loss functions: dmchain packages with the large-q tail (Si, Ge: DarkELF recipes; GaAs, C, CdTe: specs/yieldcal_*.yaml; SrCd2Sb2:
8x8x6 production). DOS: yield_dos_ext.py (complete to ~60 eV + free-electron tail).
Output: data/benchmarks/yield_fit_v4.json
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
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.dirname(__file__)]
from dmtargets.material_response import MaterialResponse
from dmtargets.ionization import CascadeELF
from yield_fit_v2 import load

D_ = dmt_expand('~/work/dmchain')
# measured pair energy, gap (eV), optical phonon (eV), approx. measured Fano, mass density (g/cm3), package
MATS = {'Si': (3.75, 1.16, 0.063, 0.115, 2.329, f'{D_}/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5'),
        'Ge': (2.96, 0.74, 0.037, 0.11, 5.323, f'{D_}/Ge/darkelf_recipe_k8/Ge_darkelf_recipe_k8_lq.mrp.h5'),
        'GaAs': (4.2, 1.51, 0.035, 0.12, 5.318, f'{D_}/GaAs/yieldcal/GaAs_yieldcal_lq.mrp.h5'),
        'C': (13.1, 5.48, 0.165, 0.08, 3.515, f'{D_}/C/yieldcal/C_yieldcal_lq.mrp.h5'),
        'CdTe': (4.43, 1.56, 0.021, 0.10, 5.85, f'{D_}/CdTe/yieldcal/CdTe_yieldcal_lq.mrp.h5')}
TARGET = ('SrCd2Sb2', 0.63, 0.022, 6.159, f'{D_}/SrCd2Sb2/tb09_k886_r2z_ecut100/SrCd2Sb2_tb09_k886_r2z_ecut100_lq.mrp.h5')
E_NT = [3.5, 4.0, 4.5, 5.0, 6.0, 8.0, 10.0]
P100K = dmt_expand('~/work/ccd_build/src/data/p100K_table.csv')
CACHE = {}


def mc(name, Dv, n_seed=2):
    if name == TARGET[0]:
        _, Eg, hw, rho, pk = TARGET
    else:
        _, Eg, hw, _, rho, pk = MATS[name]
    if name not in CACHE:
        CACHE[name] = (MaterialResponse.load(pk), load(name))
    m, d = CACHE[name]
    return CascadeELF(m, d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, hw, Dv, d['V'], rho, seed=n_seed)


def eps(name, Dv, n=1200):
    Eg = MATS[name][1] if name in MATS else TARGET[1]
    return mc(name, Dv).mean_pair_energy(50.0 if Eg < 3 else 120.0, n)


def fit_D(names, lo=3e7, hi=1e10, n_grid=15):
    """Joint D minimising the log rms of the pair energies (log grid, then a parabolic refinement in log D)."""
    g = np.geomspace(lo, hi, n_grid)
    r = np.array([np.sqrt(np.mean([np.log(eps(m, Dv)[0] / MATS[m][0]) ** 2 for m in names])) for Dv in g])
    i = int(np.clip(np.argmin(r), 1, len(g) - 2))
    x = np.log(g[i - 1:i + 2]); c = np.polyfit(x, r[i - 1:i + 2], 2)
    Dbest = float(np.exp(-c[1] / (2 * c[0]))) if c[0] > 0 else float(g[i])
    return Dbest, float(np.sqrt(np.mean([np.log(eps(m, Dbest)[0] / MATS[m][0]) ** 2 for m in names])))


def own_D(name, lo=1e7, hi=3e10):
    """D reproducing this material's measured pair energy (eps increases with D: more phonon loss)."""
    for _ in range(30):
        mid = np.sqrt(lo * hi)
        if eps(name, mid, 800)[0] < MATS[name][0]:
            lo = mid
        else:
            hi = mid
    return float(np.sqrt(lo * hi))


def target_summary(Dv):
    m = mc(TARGET[0], Dv)
    e, f = m.mean_pair_energy(50.0, 3000)
    return dict(eps=float(e), fano=float(f), P2={f'{E:g}eV': float((m.pairs(E, 3000) >= 2).mean()) for E in (1.5, 2.0, 2.5, 3.0, 3.6, 5.0)})


if __name__ == '__main__':
    names = [m for m in MATS if os.path.exists(MATS[m][5])]
    out = {'materials': names, 'model': 'CascadeELF: ee rates from the loss function (dielectric formalism), phonons by deformation potential'}
    out['own_D_eV_cm'] = {m: own_D(m) for m in names}
    print('own D', out['own_D_eV_cm'], flush=True)
    Dj, rms = fit_D(names)
    T = np.loadtxt(P100K, delimiter=',')
    nref = (T[:, 1:] * np.arange(1, T.shape[1])).sum(1) / np.maximum(T[:, 1:].sum(1), 1e-12)
    msi = mc('Si', Dj)
    out['joint'] = dict(D_eV_cm=Dj, rms_log=rms,
                        per_material={m: dict(zip(('eps', 'fano'), map(float, eps(m, Dj, 3000))), measured_eps=MATS[m][0], measured_fano_approx=MATS[m][3]) for m in names},
                        si_near_threshold={f'{E:g}eV': [float(msi.pairs(E, 3000).mean()), float(np.interp(E, T[:, 0], nref))] for E in E_NT},
                        SrCd2Sb2=target_summary(Dj))
    print('joint', json.dumps(out['joint'], indent=0)[:1500], flush=True)
    out['leave_one_out'] = {}
    for m in names:
        Dl, _ = fit_D([x for x in names if x != m])
        e = float(eps(m, Dl, 3000)[0])
        out['leave_one_out'][m] = dict(D_eV_cm=Dl, eps_pred=e, error_pct=100 * (e / MATS[m][0] - 1), SrCd2Sb2=target_summary(Dl))
        print('LOO', m, out['leave_one_out'][m], flush=True)
    out['loo_rms_pct'] = float(np.sqrt(np.mean([v['error_pct'] ** 2 for v in out['leave_one_out'].values()])))
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_fit_v4.json'), 'w'), indent=1)
    print('LOO rms %', out['loo_rms_pct'], flush=True)
