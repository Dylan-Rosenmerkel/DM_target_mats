"""Thermal-average hole scattering rates of converged low-energy EPW runs, relative to the production rates (2026-12-06).
The coarse-grid consistency test for the quadrupole runs: with the right quadrupoles, 8^3/4^3 and 12^3/6^3 (and 16^3/8^3) agree.
Boltzmann weight sqrt(E) exp(-E/kT) over 2-50 meV, heavy (HH) and light (LH) holes, 135 and 185 K.
    python src/analysis/compare_conv_rates.py NAME=RUN_DIR [NAME=RUN_DIR ...]   (RUN_DIR relative to $DMT_WORK/epw)
    -> data/benchmarks/conv_rates_compare.json (merged with earlier entries)
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hole_field_mc_fullband as FB                              # noqa: E402

W = os.path.join(os.path.expanduser(os.environ.get('DMT_WORK', '~/work')), 'epw')
PROD = os.path.join(W, 'Si_soc', 'run_epw_hlw_gamma')
fn = os.path.join(FB.R, 'data', 'benchmarks', 'conv_rates_compare.json')
out = json.load(open(fn)) if os.path.exists(fn) else {}
ec = (np.arange(FB.NB) + 0.5) * FB.DE / FB.QE
for T in (135, 185):
    os.environ.pop('LW_CONV', None); b = FB.epw_rate_tables(PROD, T, True)
    w = np.sqrt(ec) * np.exp(-ec / (FB.KB * T / FB.QE)); m = (ec > 0.002) & (ec < 0.05)
    for arg in sys.argv[1:]:
        name, r = arg.split('=', 1)
        os.environ['LW_CONV'] = os.path.join(W, r); c = FB.epw_rate_tables(PROD, T, True)
        out.setdefault(name, {'run': r})[str(T)] = dict(HH=float(np.sum(w[m] * c[0, m]) / np.sum(w[m] * b[0, m])),
                                                        LH=float(np.sum(w[m] * c[1, m]) / np.sum(w[m] * b[1, m])))
json.dump(out, open(fn, 'w'), indent=1)
for k, v in out.items():
    print(f"{k:14s} 135 K: HH {v['135']['HH']:.3f} LH {v['135']['LH']:.3f}   185 K: HH {v['185']['HH']:.3f} LH {v['185']['LH']:.3f}   ({v['run']})")
