"""Large-q tail: the energy SPECTRUM against QCDark2, not only the total rate (physics audit item B-O1, 2026-11-27).

The impulse-approximation (IA) tail (dmtargets.large_q, production settings: binding_eV='measured', match='none') reproduces QCDark2's
heavy-mediator TOTAL rates to 2-19 % (large_q_validation.py), but its loss function at q = 8 A^-1 integrated over 5-50 eV is 2.4-2.9x
QCDark2's. QCDark2's tables stop at omega = 50 eV, far below the free-electron Compton peak q^2/2m (244 eV at 8 A^-1). So in the range
that a CCD counts (n_e <= ~13 for omega <= 50 eV) only the low-energy tail of the Compton profile is involved, where the IA is least reliable.
Checks, for Si, Ge, GaAs (QCDark2 composite tables; QCDARK2_DIR):
  1. W(q, omega) ratio IA / QCDark2 in omega windows 5-15, 15-30, 30-50 eV at q = 5.5, 6, 8, 10, 15, 20, 30 A^-1;
  2. dR/dE for the heavy mediator (and the light mediator for reference), m = 10, 30, 100, 1000 MeV, through the CCDarkSens elf backend:
     full QCDark2 vs QCDark2 cut at 5 A^-1 + IA tail, in n_e-like energy bins (E_gap + 3.75 eV x [0,1), [1,2), ... up to 50 eV);
  3. the share of each bin's rate that comes from q > 5 A^-1 (cut / full).
Output: data/benchmarks/large_q_spectrum_check.json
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
from dmtargets.material_response import from_qcdark2       # noqa: E402
from dmtargets.large_q import extend_large_q, ia_loss       # noqa: E402
from ccdarkphys.elf.entry import compute_dRdE              # noqa: E402

QD = os.path.join(os.environ.get('QCDARK2_DIR', dmt_expand('~/work/ext/qcdark2')), 'dielectric_functions', 'composite')
CELLS = {'Si': (['Si', 'Si'], 1.11), 'Ge': (['Ge', 'Ge'], 0.67), 'GaAs': (['Ga', 'As'], 1.42)}
HALO = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)
QJ = 5.0
EPS = 3.75
tmp = tempfile.mkdtemp()


def spectrum(m, med, M, gap):
    p = m.save(os.path.join(tmp, f'{m.material}_{np.random.randint(1e9)}.mrp.h5'))
    a = compute_dRdE(m.material, med, M * 1e6, 1.0, HALO, elf_h5=p, band_gap_eV=gap)
    return np.asarray(a['E_eV']), np.asarray(a['dRdE_kg_year_eV'])


def binned(E, r, gap):
    edges = gap + EPS * np.arange(0, 14)
    edges = edges[edges <= 50.0]
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        s = (E >= lo) & (E < hi)
        out.append(float(np.trapezoid(r[s], E[s])) if s.sum() > 1 else 0.0)
    return edges.tolist(), out


def main():
    res = dict(doc=__doc__.split('Output')[0].strip(), q_join_invA=QJ, materials={})
    for mat, (sym, gap) in CELLS.items():
        full = from_qcdark2(os.path.join(QD, f'{mat}_comp.h5'), mat, E_gap_eV=gap)
        cut = from_qcdark2(os.path.join(QD, f'{mat}_comp.h5'), mat, E_gap_eV=gap)
        k = cut.q_invA <= QJ
        cut.q_invA, cut.elf, cut.eps_re, cut.eps_im = cut.q_invA[k], cut.elf[k], None, None
        tail = extend_large_q(cut, q_max_invA=float(full.q_invA[-1]), symbols=sym, match='none', binding_eV='measured')
        row = dict(W_ratio={}, spectra={})
        w = full.omega_eV
        for qq in (5.5, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0):
            i = np.argmin(abs(full.q_invA - qq))
            Wia = ia_loss([full.q_invA[i]], w, sym, full.cell_volume_A3, gap, binding_eV='measured')[0]
            r = {}
            for lo, hi in ((5, 15), (15, 30), (30, 50)):
                s = (w >= lo) & (w <= hi)
                r[f'{lo}-{hi}eV'] = float(np.trapezoid(Wia[s], w[s]) / max(np.trapezoid(full.elf[i, s], w[s]), 1e-300))
            row['W_ratio'][f'q{qq:g}'] = r
        print(mat, 'W ratio IA/QCDark2:', json.dumps(row['W_ratio']), flush=True)
        for med in ('heavy', 'light'):
            for M in (10, 30, 100, 1000):
                Ef, rf = spectrum(full, med, M, gap)
                Ec, rc = spectrum(cut, med, M, gap)
                Et, rt = spectrum(tail, med, M, gap)
                edges, bf = binned(Ef, rf, gap)
                _, bc = binned(Ec, rc, gap)
                _, bt = binned(Et, rt, gap)
                row['spectra'][f'{med}|{M}'] = dict(bin_edges_eV=edges, full=bf, cut=bc, tail=bt,
                                                   tail_over_full=[t / f if f else None for t, f in zip(bt, bf)],
                                                   cut_over_full=[c / f if f else None for c, f in zip(bc, bf)])
                print(f"{mat} {med:5s} {M:5d} MeV  tail/full per bin: " +
                      ' '.join(f'{t / f:.2f}' if f else '-' for t, f in zip(bt, bf)) +
                      '   | share from q>5: ' + ' '.join(f'{1 - c / f:.2f}' if f else '-' for c, f in zip(bc, bf)), flush=True)
        res['materials'][mat] = row
    json.dump(res, open(os.path.join(ROOT, 'data', 'benchmarks', 'large_q_spectrum_check.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
