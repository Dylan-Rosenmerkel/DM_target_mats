"""Validation of the large-q impulse-approximation tail (dmtargets.large_q, plan item G4) against QCDark2's all-q tables.

For Si, Ge, GaAs: take QCDark2's loss function, cut it at q_join = 5 A^-1 (our DFT range), append the IA tail (binding: aligned HF / measured semicore levels; match = none / scale),
and compare heavy- and light-mediator rates with the full QCDark2 table (q to 47 A^-1), all through the CCDarkSens elf backend.
Also: W(q, omega) of the tail vs QCDark2 at q = 8, 15, 30 A^-1.
Output: data/benchmarks/large_q_validation.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys, tempfile
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.join(ROOT, 'integrations', 'ccdarksens', 'python')]
from dmtargets.material_response import from_qcdark2
from dmtargets.large_q import extend_large_q, ia_loss
from ccdarkphys.elf.entry import compute_dRdE

QD = os.path.join(dmt_expand(os.environ.get('QCDARK2_DIR', '~/work/ext/qcdark2')), 'dielectric_functions', 'composite')
CELLS = {'Si': (['Si', 'Si'], 1.11), 'Ge': (['Ge', 'Ge'], 0.67), 'GaAs': (['Ga', 'As'], 1.42)}
HALO = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)
QJ = float(os.environ.get('Q_JOIN', 5.0))
tmp = tempfile.mkdtemp()


def rate(m, med, M, gap):
    p = m.save(os.path.join(tmp, f'{m.material}_{np.random.randint(1e9)}.mrp.h5'))
    a = compute_dRdE(m.material, med, M * 1e6, 1.0, HALO, elf_h5=p, band_gap_eV=gap)
    return float(np.trapezoid(a['dRdE_kg_year_eV'], a['E_eV']))


out = dict(q_join_invA=QJ, materials={})
for mat, (sym, gap) in CELLS.items():
    full = from_qcdark2(os.path.join(QD, f'{mat}_comp.h5'), mat, E_gap_eV=gap)
    cut = from_qcdark2(os.path.join(QD, f'{mat}_comp.h5'), mat, E_gap_eV=gap)
    k = cut.q_invA <= QJ
    cut.q_invA, cut.elf, cut.eps_re, cut.eps_im = cut.q_invA[k], cut.elf[k], None, None
    tails = {f'{b}_{mt}': extend_large_q(cut, q_max_invA=float(full.q_invA[-1]), symbols=sym, match=mt, binding_eV=(None if b == 'hf' else 'measured'))
             for b in ('hf', 'measured') for mt in ('none', 'scale')}
    row = dict(W_vs_qcdark2={}, rates={})
    for qq in (8.0, 15.0, 30.0):
        i = np.argmin(abs(full.q_invA - qq))
        Wia = ia_loss([full.q_invA[i]], full.omega_eV, sym, full.cell_volume_A3, gap, binding_eV='measured')[0]
        sel = (full.omega_eV > 5) & (full.omega_eV < 50)
        row['W_vs_qcdark2'][f'q{qq:g}'] = float(np.trapezoid(Wia[sel], full.omega_eV[sel]) / np.trapezoid(full.elf[i, sel], full.omega_eV[sel]))
    for med in ('heavy', 'light'):
        for M in (10, 30, 100, 300, 1000):
            rf = rate(full, med, M, gap)
            row['rates'][f'{med}|{M}'] = dict(cut_over_full=rate(cut, med, M, gap) / rf,
                                              **{f'tail_{mt}_over_full': rate(t, med, M, gap) / rf for mt, t in tails.items()})
    out['materials'][mat] = row
    print(mat, json.dumps(row, indent=None), flush=True)
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'large_q_validation.json'), 'w'), indent=1)
