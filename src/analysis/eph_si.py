"""Item g, part 1: first-principles electron-phonon rates for Si (dmtargets.eph) vs the fitted deformation potential, and the cascade
with NO fitted constant against the measured Si yield.
  rates: mpiexec -n 2 gpaw python eph_si.py rates    -> ~/work/eph/Si/elph_result.npz (GPAW LCAO dzp, 3x3x3 supercell, 7^3 k and q)
  eval:  python eph_si.py eval                       -> data/benchmarks/eph_si.json
  eval_epw: python eph_si.py eval_epw              -> data/benchmarks/eph_si_epw.json (DFPT/EPW rates of dft/Si_epw/run_si_epw_hot.sh)
eval: golden-rule rates per state -> energy tables (electrons, holes) at 163 K; ratio to the D = 7.65e8 eV/cm model; CascadeELF with
phonon_rates (+ the momentum-conserving factor) -> p2 at the Lewis energies, pair energy and Fano at 150 eV.
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
W = dmt_expand(os.environ.get('EPH_WORK', '~/work/eph/Si'))
BASIS = os.environ.get('EPH_BASIS', 'dzp')               # 'tzp': generated with gpaw-basis -t tzp Si (GPAW_SETUP_PATH), queue 29
SFX = '' if BASIS == 'dzp' else f'_{BASIS}'


def rates():
    from ase.build import bulk
    from dmtargets.eph import gpaw_elph
    gpaw_elph(bulk('Si', 'diamond', a=5.431), W, supercell=(3, 3, 3), basis=BASIS, kpts=7, nbands=16)   # ODD grid: an even Gamma-centred grid has k on the +-0.5 zone face and gpaw.elph's k+q check fails; 7^3: g ~3 GB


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
    pk = dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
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


def evaluate_modes():
    """Validation (2026-11-25): the all-branch first-principles electron rates are ~41x the fitted model because the ACOUSTIC coupling
    violates the acoustic sum rule (|g| ~ 400 meV flat in q instead of ~ q/sqrt(w) -> 0; GPAW zeroes it only at q = 0). Optical
    branches alone are within x1-3.5 of the fitted D at the right phonon energy. Run the same cascade (default first pair, k-space
    factor) with: the fitted D model, all first-principles branches, optical branches only -> data/benchmarks/eph_si_modes.json."""
    from dmtargets.eph import golden_rule_rates, energy_tables, deformation_potential_tables
    from dmtargets.ionization import CascadeELF
    from dmtargets.material_response import MaterialResponse
    from dmtargets.ii_kspace import load_factor
    from yield_fit_v2 import load
    r = np.load(os.path.join(W, 'elph_result.npz'), mmap_mode='r')
    g = np.nan_to_num(np.asarray(r['g'])); eps, k, w, q, nval = r['eps_kn'], r['k_kc'], np.asarray(r['omega_ql']), r['q_qc'], int(r['nval'])
    d = load('Si')
    dp = deformation_potential_tables(d['Ec'], d['gc'], np.interp(d['Ec'], d['Ev'], d['gv'], right=0.0), 7.65e8, 0.063, d['V'], 2.329, 163.0)
    pk = dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
    f0 = load_factor(json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'ii_si.json'))))
    resp = MaterialResponse.load(pk)
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))['lewis2025_pn']
    LE = sorted({x['E_eV'] for rows in data.values() for x in rows if x['E_eV'] > 4.5})
    lewis = {e: float(np.mean([x['p2'] for rows in data.values() for x in rows if x['E_eV'] == e])) for e in LE}
    out = dict(T_K=163.0, lewis_p2={f'{e:g}': v for e, v in lewis.items()}, variants={})
    for lab, modes in (('D_model', None), ('fp_all', range(6)), ('fp_optical', range(3, 6))):
        pr, rat = None, None
        if modes is not None:
            gm = g.copy()
            for l in range(6):
                if l not in modes:
                    gm[:, :, l] = 0.0
            tab = energy_tables(eps, nval, golden_rule_rates(eps, k, gm, w, q, T_K=163.0, sigma=0.03), de=0.05, emax=6.0)
            pr = {kk: tab[kk] for kk in (0, 1)}
            rat = {}
            for kind in (0, 1):
                E, em = tab[kind][0], tab[kind][1]; sel = (E > 0.3) & (E < 4)
                rat[str(kind)] = float(np.median(em[sel] / np.maximum(np.interp(E[sel], dp[kind][0], dp[kind][1]), 1e-300)))
        mc = CascadeELF(resp, d['Ev'], d['gv'], d['Ec'], d['gc'], 1.16, 0.063, 7.65e8, d['V'], 2.329, seed=4, effective_mass=True,
                        ii_factor=f0, phonon_rates=pr)
        p2 = {f'{e:g}': float((mc.pairs(e, 4000) == 2).mean()) for e in LE}
        n = mc.pairs(150.0, 2000)
        out['variants'][lab] = dict(p2=p2, rms_p2_vs_lewis=float(np.sqrt(np.mean([(p2[f'{e:g}'] - lewis[e]) ** 2 for e in LE]))),
                                    eps_150=float(150.0 / n.mean()), fano_150=float(n.var() / n.mean()), rate_ratio_to_D=rat)
        print(lab, json.dumps(out['variants'][lab]), flush=True)
    out['basis'] = BASIS
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', f'eph_si_modes{SFX}.json'), 'w'), indent=1)


def evaluate_epw():
    """B3: the cascade with DFPT/EPW rates (dft/Si_epw/run_si_epw_hot.sh) and nothing fitted -> data/benchmarks/eph_si_epw.json."""
    import glob, re
    from dmtargets.eph import epw_energy_tables, deformation_potential_tables
    from dmtargets.ionization import CascadeELF
    from dmtargets.material_response import MaterialResponse
    from dmtargets.ii_kspace import load_factor
    from yield_fit_v2 import load
    WE = dmt_expand(os.environ.get('EPW_HOT', '~/work/epw/Si_hot'))
    files = {float(re.search(r'elself\.([0-9]+(?:\.[0-9]*)?)K', f).group(1)): f for f in glob.glob(os.path.join(WE, 'linewidth.elself.*K'))}
    # 2026-12-15: the hot run now writes 1-300 K; the B3 comparison with Lewis uses 163 K (EPW_T overrides)
    T = min(files, key=lambda t: abs(t - float(os.environ.get('EPW_T', 163)))); cold = files[min(files)]
    ef = float(re.search(r'fermi_energy=([-0-9.]+)', open(os.path.join(WE, 'epw2.in')).read()).group(1))
    vbm, cbm = (float(x) for x in re.findall(r'highest occupied, lowest unoccupied level \(ev\):\s+([-0-9.]+)\s+([-0-9.]+)',
                                               open(os.path.join(WE, 'nscf.out')).read())[-1])
    hw = np.clip(np.loadtxt(os.path.join(WE, 'matdyn', 'si.freq.gp'))[:, 1:], 0, None).mean(0) * 1.23984e-4   # branch means (eV)
    tab = epw_energy_tables(cold, files[T], hw, T, vbm - ef, cbm - ef, de=0.05, emax=8.0)
    d = load('Si')
    dp = deformation_potential_tables(d['Ec'], d['gc'], np.interp(d['Ec'], d['Ev'], d['gv'], right=0.0), 7.65e8, 0.063, d['V'], 2.329, T)
    out = dict(T_K=T, hw_branch_eV=hw.tolist(), pbe_gap_eV=cbm - vbm, tables={}, ratio_to_D_model={})
    for kind in (0, 1):
        E, em, ab, h = tab[kind]
        out['tables'][str(kind)] = dict(E=E.tolist(), em=em.tolist(), ab=ab.tolist(), hw=h.tolist())
        sel = (E > 0.3) & (E < 4)
        out['ratio_to_D_model'][str(kind)] = float(np.median(em[sel] / np.maximum(np.interp(E[sel], dp[kind][0], dp[kind][1]), 1e-300)))
    pk = dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
    f0 = load_factor(json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'ii_si.json'))))
    mc = CascadeELF(MaterialResponse.load(pk), d['Ev'], d['gv'], d['Ec'], d['gc'], 1.16, 0.063, 7.65e8, d['V'], 2.329, seed=4,
                    effective_mass=True, ii_factor=f0, phonon_rates={k: tab[k] for k in (0, 1)})
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))['lewis2025_pn']
    LE = sorted({x['E_eV'] for rows in data.values() for x in rows if x['E_eV'] > 4.5})
    out['p2_vs_lewis'] = {f'{e:g}': [float((mc.pairs(e, 4000) == 2).mean()),
                                     float(np.mean([x['p2'] for rows in data.values() for x in rows if x['E_eV'] == e]))] for e in LE}
    n = mc.pairs(150.0, 2000)
    out['eps_150'], out['fano_150'] = float(150.0 / n.mean()), float(n.var() / n.mean())
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'eph_si_epw.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'tables'}, indent=1))


if __name__ == '__main__':
    {'rates': rates, 'eval': evaluate, 'eval_modes': evaluate_modes, 'eval_epw': evaluate_epw}[sys.argv[1]]()
