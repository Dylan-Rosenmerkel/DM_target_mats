"""Apply the large-q IA tail (validated in large_q_validation.py) to the dmchain packages: Si, Ge (DarkELF recipe) and SrCd2Sb2
(ecut_resp 100 eV). Writes <package>_lq.mrp.h5 next to each package, rates with/without the tail, Si/Ge against QCDark2's full tables,
and the SrCd2Sb2 sensitivity to the semicore binding energies (Cd 4d, Sr 4p, Sb 4d shifted by +-1.5 eV).
Output: data/benchmarks/large_q_apply.json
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
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.join(ROOT, 'integrations', 'ccdarksens', 'python')]
from dmtargets.material_response import MaterialResponse, from_qcdark2
from dmtargets.large_q import extend_large_q, SEMICORE_EB
from ccdarkphys.elf.entry import compute_dRdE

D = os.path.join(ROOT, 'data', 'dmchain')
QD = os.path.join(dmt_expand(os.environ.get('QCDARK2_DIR', '~/work/ext/qcdark2')), 'dielectric_functions', 'composite')
PK = {'Si': f'{D}/Si/darkelf_recipe/Si_darkelf_recipe.mrp.h5', 'Ge': f'{D}/Ge/darkelf_recipe_k8/Ge_darkelf_recipe_k8.mrp.h5',
      'SrCd2Sb2': f'{D}/SrCd2Sb2/tb09_k664_r2z_ecut100/SrCd2Sb2_tb09_k664_r2z_ecut100.mrp.h5'}
HALO = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)
MASSES = (1, 3, 10, 30, 100, 300, 1000)


def rates(path, mat, gap):
    return {f'{med}|{M}': float(np.trapezoid(*(lambda a: (a['dRdE_kg_year_eV'], a['E_eV']))(
        compute_dRdE(mat, med, M * 1e6, 1.0, HALO, elf_h5=path, band_gap_eV=gap)))) for med in ('heavy', 'light') for M in MASSES}


out = {}
for mat, p in PK.items():
    m = MaterialResponse.load(p)
    lq = extend_large_q(m, q_max_invA=50.0)
    plq = p.replace('.mrp.h5', '_lq.mrp.h5'); lq.save(plq)
    r0, r1 = rates(p, mat, m.E_gap_eV), rates(plq, mat, m.E_gap_eV)
    row = dict(package=os.path.relpath(plq, ROOT), q_join=float(m.q_invA[-1]), lq_over_dft={k: r1[k] / r0[k] for k in r0})
    if mat in ('Si', 'Ge'):
        qc = from_qcdark2(os.path.join(QD, f'{mat}_comp.h5'), mat, E_gap_eV=m.E_gap_eV)
        pq = f'/tmp/{mat}_qc_full.mrp.h5'; qc.save(pq)
        rq = rates(pq, mat, m.E_gap_eV)
        row['dft_over_qcdark2'] = {k: r0[k] / rq[k] for k in r0}
        row['lq_over_qcdark2'] = {k: r1[k] / rq[k] for k in r0}
    if mat == 'SrCd2Sb2':
        sens = {}
        for d in (-1.5, 1.5):
            b = dict(SEMICORE_EB); b.update({k: SEMICORE_EB[k] + d for k in ('Cd 4d', 'Sr 4p', 'Sb 4d')})
            ps = p.replace('.mrp.h5', f'_lq_shift{d:+.1f}.mrp.h5')
            extend_large_q(m, q_max_invA=50.0, binding_eV=b).save(ps)
            rs = rates(ps, mat, m.E_gap_eV); os.remove(ps)
            sens[f'{d:+.1f}eV'] = {k: rs[k] / r1[k] for k in r1}
        row['binding_shift_over_lq'] = sens
    out[mat] = row
    print(mat, json.dumps({k: (({kk: round(vv, 3) for kk, vv in v.items()}) if isinstance(v, dict) and all(isinstance(x, float) for x in v.values()) else v) for k, v in row.items()}), flush=True)
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'large_q_apply.json'), 'w'), indent=1)
