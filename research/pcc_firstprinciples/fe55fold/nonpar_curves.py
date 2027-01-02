"""Dec 18: non-parabolic conduction band in the band-gap narrowing (bgn/bgn_nonpar.py, opt-in), folded into the collection curve.
Nothing fitted to Fe-55. The collection model sees the narrowing only through p0 ~ exp(dEg/kT - eta_F), so the non-parabolic run's
full change of ln p0 (gap part + chemical-potential part, d_lnp0) is entered as a p0-equivalent gap: dEg_eff = dEg_default + kT*(d_lnp0 - d_lnp0(1e16)).
The low-density limit of d_lnp0 is the change of the thermal Nc alone; the collection model takes n_i from measurement, which already
contains the true Nc, so that constant is removed (it is 0.023 at 135 K and 0.061 at 300 K).
Writes results/bgn_rpa_nonpar_eff.json (bgn_rpa.json format, T=135 and 300) and curves_nonpar.npz
(fold: CURVES=curves_nonpar.npz TAG=_default_bs OUT_TAG=_nonpar python chi2_diag.py)."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'tail'), HERE]
RES = os.path.join(TOP, 'results')
KB = 8.617333e-5
base = json.load(open(os.path.join(RES, 'bgn_rpa.json')))
npj = json.load(open(os.path.join(RES, 'bgn_rpa_nonpar.json')))
out = {'doc': 'p0-equivalent non-parabolic narrowing: dEg = default dEg + kT*d_lnp0 (fe55fold/nonpar_curves.py)', 'T': {}}
for T in ('135', '300'):
    rows = []
    off = min(npj['T'][T], key=lambda x: x['N'])['d_lnp0']
    for ra, rb in zip(base['T'][T], npj['T'][T]):
        assert abs(ra['N'] / rb['N'] - 1) < 1e-9 and abs(rb['par']['dEg'] - ra['dEg']) < 1e-6, (T, ra['N'])
        rows.append({'N': ra['N'], 'n_cm3': ra['n_cm3'], 'dEg': ra['dEg'] + KB * float(T) * (rb['d_lnp0'] - off),
                     'dEg_default': ra['dEg'], 'dEg_np_gap_only': rb['np']['dEg'], 'd_lnp0': rb['d_lnp0'], 'd_lnp0_offset': off})
    out['T'][T] = rows
json.dump(out, open(os.path.join(RES, 'bgn_rpa_nonpar_eff.json'), 'w'), indent=1)

import compare_paula_recomputed as r  # noqa: E402
import default_profile as dp  # noqa: E402
r.pc.set_bgn(r.pc.BGN_DEFAULT)
C = r.auger_C(); tab = dp.default_table(r.ZG)
cur = {'this work': r.run('H4', tab, 'fp', C)}
os.environ['BGN_JSON'] = 'bgn_rpa_nonpar_eff.json'; r.pc.set_bgn(r.pc.BGN_DEFAULT)
cur['gap narrowing: non-parabolic conduction band'] = r.run('H4', tab, 'fp', C)
os.environ.pop('BGN_JSON'); r.pc.set_bgn(r.pc.BGN_DEFAULT)
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_nonpar.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:58s}', '/'.join(f'{np.interp(q, v, r.ZG):.3f}' for q in (0.1, 0.5, 0.9)))
