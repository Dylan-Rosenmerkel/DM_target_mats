"""Dec 18 (opt-in investigation): minority-hole mobility at 135 K with the electron screening of the NON-parabolic conduction band.
transport/hole_mobility.py with the calculated donor statistics (as mott/run_mobility.py, the default 'fp' table
hole_mobility_fp_mott.json), and one change: ks^2 = 4 pi e^2/eps dn/dmu is multiplied by (dn/dmu)_np / (dn/dmu)_par at the
same n (np_inv_lib.ks_ratio: DFT valley DOS of bgn_nonpar vs the parabola with the same band-bottom mass). Everything else is
kept parabolic-consistent (eta and the electron gas in the e-h collision integral, the Lindhard q-shape L(q)), so this isolates
the screening-strength change. MODE=par reproduces the default table (check). -> results/np_inv_mobility_135[_par].json"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(TOP, 'mott'), os.path.join(TOP, 'transport')]
import np_inv_lib as L  # noqa: E402
import install  # noqa: E402
import hole_mobility as hm  # noqa: E402

MODE = os.environ.get('MODE', 'np')
T = 135.0
install.install(hm.cm, 'donor_mott.json')
eg0 = hm.electron_gas
rk = L.ks_ratio(T)


def electron_gas(N, T_):
    n, eta, ks = eg0(N, T_)
    if MODE == 'np':
        ks = ks * np.sqrt(rk(n))
    return n, eta, ks


hm.electron_gas = electron_gas
mu_L, src = hm.load_phonon(os.path.join(TOP, 'transport', 'phonon_gwsqp360k20_f1.json'))
hm.PHONON_RATES = hm.load_phonon_rates(os.path.join(TOP, 'transport', 'hole_phonon_rates_gwsqp_k20_f1.json'))
Ns = np.logspace(15, 20.6, 24)
if os.environ.get('NS'):
    Ns = np.array([float(x) for x in os.environ['NS'].split(',')])
st = hm.band_stats(T)
tab = hm.mobility(Ns, T, mu_L, st, parts=True, variants=False)
ref = {round(np.log10(r['N']), 3): r['mu'] for r in json.load(open(os.path.join(L.RES, 'hole_mobility_fp_mott.json')))['T']['135']['table']}
for r in tab:
    r['ks_ratio_sq'] = float(rk(r['n'])) if MODE == 'np' else 1.0
    r['mu_default'] = ref.get(round(np.log10(r['N']), 3))
    print(f"N {r['N']:.2e} n {r['n']:.2e} ks {r['ks']:.4f} (x{np.sqrt(r['ks_ratio_sq']):.3f})  mu {r['mu']:7.1f}  default {r['mu_default']}", flush=True)
json.dump(dict(doc=__doc__, mode=MODE, T=T, phonon_source=src, table=tab),
          open(os.path.join(L.RES, f"np_inv_mobility_135{'' if MODE == 'np' else '_par'}.json"), 'w'), indent=1)
