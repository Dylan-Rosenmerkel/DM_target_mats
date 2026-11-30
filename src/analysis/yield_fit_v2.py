"""Charge-yield model, second round (plan item Y4): refit with high-energy DOS and compare two cascade models.

Changes against yield_universality.py (first round):
  * DOS complete to ~35 eV above the CBM (yield_dos_ext.py) and continued with a free-electron sqrt(E) tail (extend_dos); the first
    round's DOS stopped at 9-25 eV, above which the energy sharing was uniform.
  * Two models, each with two parameters fitted jointly to the measured pair energies of Si, Ge, GaAs, diamond and CdTe:
      const : constant ionization probability per phonon step 1/(1+r), hard threshold E_th (CascadeMC, first round)
      rk    : golden-rule rates from the DOS, W_ii = A Phi(eps - E_g) vs W_ph = g(eps - hw), plus a hard threshold E_th (CascadeRK)
  * Leave-one-out for both; the Fano factor at the fitted parameters is reported against approximate measured values (not fitted).
Output: data/benchmarks/yield_fit_v2.json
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
from dmtargets.ionization import CascadeMC, CascadeRK, extend_dos

W = dmt_expand('~/work/yield_univ')
# measured pair energy (eV), gap at that temperature (eV), optical-phonon energy (eV), approximate measured Fano factor
MATS = {'Si': (3.75, 1.16, 0.063, 0.115), 'Ge': (2.96, 0.74, 0.037, 0.11), 'GaAs': (4.2, 1.51, 0.035, 0.12),
        'C': (13.1, 5.48, 0.165, 0.08), 'CdTe': (4.43, 1.56, 0.021, 0.10)}
TARGETS = {'SrCd2Sb2': (0.63, 0.022)}


def load(name):
    d = dict(np.load(os.path.join(W, f'{name}_dosx.npz')))
    Ec, gc = extend_dos(d['Ec'], d['gc'], float(d['e_complete_c']), emax=130.0)
    Ev, gv = np.arange(len(Ec)) * (Ec[1] - Ec[0]), None
    gv = np.interp(Ev, d['Ev'], d['gv'], right=0.0)
    return dict(Ev=Ev, gv=gv, Ec=Ec, gc=gc, V=float(d['volume_A3']), e_complete=float(d['e_complete_c']))


def model(kind, d, Eg, hw, p, q, seed=2):
    if kind == 'const':
        return CascadeMC(d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, hw, p, seed=seed, Eth=q * Eg)
    return CascadeRK(d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, hw, p, seed=seed, Eth=q * Eg, volume_A3=d['V'])


def eps(kind, d, Eg, hw, p, q, n=1500):
    return model(kind, d, Eg, hw, p, q).mean_pair_energy(50.0 if Eg < 3 else 120.0, n)


GRIDS = {'const': (np.geomspace(0.5, 100, 14), np.arange(1.0, 3.41, 0.2)),
         'rk': (np.geomspace(1e2, 1e9, 22), np.arange(1.0, 2.61, 0.2))}


def fit(kind, names, D):
    pg, qg = GRIDS[kind]
    best = (None, None, np.inf)
    for q in qg:
        for p in pg:
            err = [np.log(eps(kind, D[m], MATS[m][1], MATS[m][2], p, q, 800)[0] / MATS[m][0]) for m in names]
            rms = float(np.sqrt(np.mean(np.square(err))))
            if rms < best[2]:
                best = (float(p), float(q), rms)
    return best


if __name__ == '__main__':
    D = {m: load(m) for m in MATS}
    T = {t: load(t) for t in TARGETS if os.path.exists(os.path.join(W, f'{t}_dosx.npz'))}
    out = {'dos_complete_eV': {m: d['e_complete'] for m, d in {**D, **T}.items()}}
    for kind in ('const', 'rk'):
        p, q, rms = fit(kind, list(MATS), D)
        res = dict(param=p, Eth_over_Eg=q, rms_log=rms, per_material={}, leave_one_out={})
        for m in MATS:
            e, f = eps(kind, D[m], MATS[m][1], MATS[m][2], p, q, 3000)
            res['per_material'][m] = dict(eps=float(e), fano=float(f), measured_eps=MATS[m][0], measured_fano_approx=MATS[m][3])
        for m in MATS:
            pp, qq, _ = fit(kind, [x for x in MATS if x != m], D)
            e = float(eps(kind, D[m], MATS[m][1], MATS[m][2], pp, qq, 3000)[0])
            res['leave_one_out'][m] = dict(param=pp, Eth_over_Eg=qq, eps_pred=e, error_pct=100 * (e / MATS[m][0] - 1))
            print(kind, m, res['leave_one_out'][m], flush=True)
        res['loo_rms_pct'] = float(np.sqrt(np.mean([v['error_pct'] ** 2 for v in res['leave_one_out'].values()])))
        for t, (Eg, hw) in TARGETS.items():
            if t in T:
                e, f = eps(kind, T[t], Eg, hw, p, q, 3000)
                band = [float(eps(kind, T[t], Eg, hw, v['param'], v['Eth_over_Eg'], 3000)[0]) for v in res['leave_one_out'].values()]
                res[t] = dict(eps=float(e), fano=float(f), loo_band=band)
        out[kind] = res
        print(kind, 'fit', p, q, 'rms', rms, 'LOO rms %', res['loo_rms_pct'], flush=True)
        json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_fit_v2.json'), 'w'), indent=1)
