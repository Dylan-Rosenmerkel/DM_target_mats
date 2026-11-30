"""Charge-yield model transferability (plan item Y3): fit the cascade model's (r, E_th/E_g) jointly to semiconductors with measured
pair energies, then leave-one-out: predict each material from the others. The leave-one-out spread is the honest uncertainty of a
predicted pair energy for a new material (SrCd2Sb2), until it is measured.

Materials (measured eps, gap at the measurement temperature, LO/optical phonon energy):
  Si 3.75 eV (100 K; CCDarkSens p100K, Ramanathan & Kurinsky 2020)  Eg 1.16  hw 63 meV
  Ge 2.96 eV (77 K)                                               Eg 0.74  hw 37 meV
  GaAs 4.2 eV                                                      Eg 1.51  hw 35 meV
  diamond 13.1 eV                                                  Eg 5.48  hw 165 meV
  CdTe 4.43 eV                                                     Eg 1.56  hw 21 meV
DOS: PBE (GPAW, 16^3 k, Gaussian 0.1 eV), conduction band referenced to the measured gap (only the DOS shape enters).
Output: data/benchmarks/yield_universality.json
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
from dmtargets.ionization import CascadeMC

W = dmt_expand('~/work/yield_univ'); os.makedirs(W, exist_ok=True)
MATS = {'Si': ('diamond', 5.431, 3.75, 1.16, 0.063), 'Ge': ('diamond', 5.658, 2.96, 0.74, 0.037),
        'GaAs': ('zincblende', 5.653, 4.2, 1.51, 0.035), 'C': ('diamond', 3.567, 13.1, 5.48, 0.165),
        'CdTe': ('zincblende', 6.481, 4.43, 1.56, 0.021)}
TARGET = {'SrCd2Sb2': (dmt_expand('~/work/dmchain/SrCd2Sb2/tb09_k664_r2z/dos_target.npz'), 0.63, 0.022)}


def dos(name, struct, a):
    f = os.path.join(W, f'{name}_dos.npz')
    if not os.path.exists(f):
        from ase.build import bulk
        from gpaw import GPAW, PW, FermiDirac
        from dmtargets.ionization import dos_from_gpaw
        at = bulk(name, struct, a=a)
        at.calc = GPAW(mode=PW(500), xc='PBE', kpts={'size': (16, 16, 16), 'gamma': True}, occupations=FermiDirac(0.01),
                       txt=os.path.join(W, f'{name}.txt'))
        at.get_potential_energy()
        nb = int(round(at.calc.get_number_of_electrons())) // 2 + 16
        calc = at.calc.fixed_density(nbands=nb, convergence={'bands': nb - 4}, txt=os.path.join(W, f'{name}_bands.txt'))
        Ev, gv, Ec, gc, g0 = dos_from_gpaw(calc, width=0.1)
        np.savez(f, Ev=Ev, gv=gv, Ec=Ec, gc=gc, Eg_dft=g0)
    return dict(np.load(f))


def eps(d, Eg, hw, r, ratio, n=3000):
    return CascadeMC(d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, hw, r, seed=2, Eth=ratio * Eg).mean_pair_energy(50.0 if Eg < 3 else 120.0, n)


def fit(names, D, r_grid, q_grid):
    best = (None, None, np.inf)
    for q in q_grid:
        for r in r_grid:
            err = [np.log(eps(D[m], MATS[m][3], MATS[m][4], r, q, 1500)[0] / MATS[m][2]) for m in names]
            rms = float(np.sqrt(np.mean(np.square(err))))
            if rms < best[2]:
                best = (float(r), float(q), rms)
    return best


if __name__ == '__main__':
    D = {m: dos(m, v[0], v[1]) for m, v in MATS.items()}
    rg, qg = np.geomspace(0.5, 100, 14), np.arange(1.0, 3.41, 0.2)   # first grid (0.5-20, 1.6-3.4) hit its edges
    r, q, rms = fit(list(MATS), D, rg, qg)
    out = dict(global_fit=dict(r=r, Eth_over_Eg=q, rms_log=rms,
                               per_material={m: dict(zip(('eps', 'fano'), map(float, eps(D[m], MATS[m][3], MATS[m][4], r, q))), measured=MATS[m][2]) for m in MATS}),
               leave_one_out={})
    for m in MATS:
        rr, qq, _ = fit([x for x in MATS if x != m], D, rg, qg)
        e = float(eps(D[m], MATS[m][3], MATS[m][4], rr, qq)[0])
        out['leave_one_out'][m] = dict(r=rr, Eth_over_Eg=qq, eps_pred=e, measured=MATS[m][2], error_pct=100 * (e / MATS[m][2] - 1))
        print(m, out['leave_one_out'][m], flush=True)
    errs = np.array([v['error_pct'] for v in out['leave_one_out'].values()])
    out['loo_rms_pct'] = float(np.sqrt(np.mean(errs ** 2)))
    for t, (f, Eg, hw) in TARGET.items():
        d = dict(np.load(f))
        out[t] = dict(eps_global=float(eps(d, Eg, hw, r, q)[0]), loo_band=[float(eps(d, Eg, hw, v['r'], v['Eth_over_Eg'])[0]) for v in out['leave_one_out'].values()])
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_universality.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'global_fit'}, indent=1))
