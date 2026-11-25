"""Item g, part 1: first-principles electron-phonon rates for Si (dmtargets.eph) vs the fitted deformation potential, and the cascade
with NO fitted constant against the measured Si yield.
  rates: mpiexec -n 2 gpaw python eph_si.py rates    -> ~/work/eph/Si/elph_result.npz (GPAW LCAO dzp, 3x3x3 supercell, 7^3 k and q)
  eval:  python eph_si.py eval                       -> data/benchmarks/eph_si.json
eval: golden-rule rates per state -> energy tables (electrons, holes) at 163 K; ratio to the D = 7.65e8 eV/cm model; CascadeELF with
phonon_rates (+ the momentum-conserving factor) -> p2 at the Lewis energies, pair energy and Fano at 150 eV.
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
W = os.path.expanduser('~/work/eph/Si')


def rates():
    from ase.build import bulk
    from dmtargets.eph import gpaw_elph
    gpaw_elph(bulk('Si', 'diamond', a=5.431), W, supercell=(3, 3, 3), basis='dzp', kpts=7, nbands=16)   # ODD grid: an even Gamma-centred grid has k on the +-0.5 zone face and gpaw.elph's k+q check fails; 7^3: g ~3 GB


def evaluate():
    from dmtargets.eph import golden_rule_rates, energy_tables, deformation_potential_tables
    from dmtargets.ionization import CascadeELF
    from dmtargets.material_response import MaterialResponse
    from dmtargets.ii_kspace import load_factor
    from yield_fit_v2 import load
    r = dict(np.load(os.path.join(W, 'elph_result.npz')))
    rt = golden_rule_rates(r['eps_kn'], r['k_kc'], r['g'], r['omega_ql'], r['q_qc'], T_K=163.0, sigma=0.03)
    tab = energy_tables(r['eps_kn'], int(r['nval']), rt, de=0.05, emax=6.0)
    d = load('Si')
    dp = deformation_potential_tables(d['Ec'], d['gc'], np.interp(d['Ec'], d['Ev'], d['gv'], right=0.0), 7.65e8, 0.063, d['V'], 2.329, 163.0)
    out = dict(T_K=163.0, tables={}, ratio_to_D_model={})
    for kind in (0, 1):
        E, em, ab, hw = tab[kind]
        out['tables'][str(kind)] = dict(E=E.tolist(), em=em.tolist(), ab=ab.tolist(), hw=hw.tolist())
        Ed, emd = dp[kind][0], dp[kind][1]
        sel = (E > 0.3) & (E < 4)
        out['ratio_to_D_model'][str(kind)] = float(np.median(em[sel] / np.maximum(np.interp(E[sel], Ed, emd), 1e-300)))
    pk = os.path.expanduser('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
    f0 = load_factor(json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'ii_si.json'))))
    mc = CascadeELF(MaterialResponse.load(pk), d['Ev'], d['gv'], d['Ec'], d['gc'], 1.16, 0.063, 7.65e8, d['V'], 2.329, seed=4,
                    effective_mass=True, ii_factor=f0, phonon_rates={k: tab[k] for k in (0, 1)})
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))['lewis2025_pn']
    LE = sorted({x['E_eV'] for rows in data.values() for x in rows if x['E_eV'] > 4.5})
    out['p2_vs_lewis'] = {f'{e:g}': [float((mc.pairs(e, 4000) == 2).mean()),
                                     float(np.mean([x['p2'] for rows in data.values() for x in rows if x['E_eV'] == e]))] for e in LE}
    n = mc.pairs(150.0, 2000)
    out['eps_150'], out['fano_150'] = float(150.0 / n.mean()), float(n.var() / n.mean())
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'eph_si.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'tables'}, indent=1))


if __name__ == '__main__':
    {'rates': rates, 'eval': evaluate}[sys.argv[1]]()
