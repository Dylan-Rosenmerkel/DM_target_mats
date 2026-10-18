"""Additive SOC correction for the GPAW calibration gaps (see qe_soc_bench.py) and the corrected calibration table.

Delta_SOC = signed(QE PBE+scSOC, k*) - signed(GPAW PBE+nscSOC, k*); both from the same character rule at the same k*.
Corrected gap(xc) = GPAW gap(xc) + Delta_SOC. Topological insulators (compare='band': SnTe, Bi2Se3) use the band-index gap
at k* instead of the signed gap. For the low-T variants the Delta of the parent material is used.
Usage: python soc_correction.py QE_DIR BENCH_DIR   -> data/benchmarks/soc_correction.json + printed table
"""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'src'))
from dftkit.gpaw_gap import signed_gap_from_char
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'benchmarks', 'soc_correction.json')


def signed_at_k(ci):
    """Signed gap at the analysis k-point only (the bench 'signed_gap' uses the global band gap when not inverted). The ordering
    is re-derived with the current rule (min-weight guard), not taken from the stored flag."""
    E = np.asarray(ci['energies']); j = ci['nocc'] - ci['lo']
    return signed_gap_from_char(ci, float(E[j] - E[j - 1]))[0]


qe_dir, bench_dir = sys.argv[1], sys.argv[2]
mats = ['Si', 'Ge', 'GaAs', 'InSb', 'InAs', 'GaSb', 'PbTe', 'SnTe', 'Bi2Se3', 'PbTe_lowT', 'SnTe_lowT']
table = {}
print(f"{'':10s} {'Delta':>7s} | {'expt':>5s} {'PBE':>7s} {'r2SCAN':>7s} {'TB09':>7s}   (corrected signed / band gap, meV)")
for m in mats:
    parent = m.split('_')[0]
    fq = os.path.join(qe_dir, f'qe_soc_{parent}.json')
    if not os.path.exists(fq):
        continue
    q = json.load(open(fq)); g = json.load(open(os.path.join(bench_dir, f'bench_{parent}_pbe.json')))
    band = g['compare'] == 'band'
    if band:
        # topological insulators: the measured gap is the (positive) band gap of the inverted bands -> correct that
        E = np.asarray(g['char']['energies']); j = g['char']['nocc'] - g['char']['lo']
        gp = float(E[j] - E[j - 1]); delta = q['band_gap_k'] - gp; key = 'indirect'
    else:
        gp = signed_at_k(g['char']); delta = q['signed_gap'] - gp; key = 'signed_gap'
    row = dict(delta_soc=delta, quantity='band gap' if band else 'signed gap', qe=q['band_gap_k'] if band else q['signed_gap'],
               gpaw_pbe_k=gp, qe_inverted=q['inverted'])
    for xc in ('pbe', 'r2scan', 'tb09'):
        f = os.path.join(bench_dir, f'bench_{m}_{xc}.json')
        if os.path.exists(f):
            b = json.load(open(f)); row.update(eg_expt=b['eg_expt'], compare=b['compare'])
            if b.get('char') and key == 'signed_gap':      # re-derive with the current rule (min-weight guard, 2026-10-18)
                b['signed_gap'] = signed_gap_from_char(b['char'], b['indirect'])[0]
            row[xc] = dict(gpaw=b[key], corrected=b[key] + delta, gpaw_inverted=(b.get('char') or {}).get('inverted'))
    table[m] = row
    print(f"{m:10s} {1e3 * delta:7.1f} | {1e3 * row['eg_expt']:5.0f} " +
          ' '.join(f"{1e3 * row[x]['corrected']:7.0f}" if x in row else '      -' for x in ('pbe', 'r2scan', 'tb09')))
os.makedirs(os.path.dirname(OUT), exist_ok=True)
json.dump(table, open(OUT, 'w'), indent=1)
