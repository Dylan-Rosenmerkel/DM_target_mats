"""Additive SOC correction for the GPAW calibration gaps (see qe_soc_bench.py) and the corrected calibration table.

Delta_SOC = signed(QE PBE+scSOC, k*) - signed(GPAW PBE+nscSOC, k*); both from the same character rule at the same k*.
Corrected gap(xc) = GPAW gap(xc) + Delta_SOC. For the low-T variants the Delta of the parent material is used.
Usage: python soc_correction.py QE_DIR BENCH_DIR   -> data/benchmarks/soc_correction.json + printed table
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', '..', 'data', 'benchmarks', 'soc_correction.json')


def signed_at_k(ci):
    """Signed gap at the analysis k-point only (the bench 'signed_gap' uses the global band gap when not inverted)."""
    E = np.asarray(ci['energies']); j = ci['nocc'] - ci['lo']
    if ci['inverted']:
        return float(E[ci['n_star'] - ci['lo']] - E[j])
    return float(E[j] - E[j - 1])


qe_dir, bench_dir = sys.argv[1], sys.argv[2]
mats = ['InSb', 'InAs', 'GaSb', 'PbTe', 'SnTe', 'Bi2Se3', 'PbTe_lowT', 'SnTe_lowT']
table = {}
print(f"{'':10s} {'Delta':>7s} | {'expt':>5s} {'PBE':>7s} {'r2SCAN':>7s} {'TB09':>7s}   (corrected signed / band gap, meV)")
for m in mats:
    parent = m.split('_')[0]
    fq = os.path.join(qe_dir, f'qe_soc_{parent}.json')
    if not os.path.exists(fq):
        continue
    q = json.load(open(fq)); g = json.load(open(os.path.join(bench_dir, f'bench_{parent}_pbe.json')))
    delta = q['signed_gap'] - signed_at_k(g['char'])
    row = dict(delta_soc=delta, qe_signed=q['signed_gap'], gpaw_pbe_signed_k=signed_at_k(g['char']), qe_inverted=q['inverted'])
    for xc in ('pbe', 'r2scan', 'tb09'):
        f = os.path.join(bench_dir, f'bench_{m}_{xc}.json')
        if os.path.exists(f):
            b = json.load(open(f)); row.update(eg_expt=b['eg_expt'], compare=b['compare'])
            row[xc] = dict(gpaw=b['signed_gap'], corrected=b['signed_gap'] + delta)
    table[m] = row
    print(f"{m:10s} {1e3 * delta:7.1f} | {1e3 * row['eg_expt']:5.0f} " +
          ' '.join(f"{1e3 * row[x]['corrected']:7.0f}" if x in row else '      -' for x in ('pbe', 'r2scan', 'tb09')))
os.makedirs(os.path.dirname(OUT), exist_ok=True)
json.dump(table, open(OUT, 'w'), indent=1)
