"""Dec 18 gap-closing checks folded into the collection curve (nothing fitted to Fe-55; each kept whichever way it moves):
  - gap narrowing beyond RPA: Hubbard local-field factor x1 / x2 (bgn/bgn_lfc.py -> results/bgn_rpa_lfc{1,2}.json);
  - Auger with dynamically screened Coulomb factor: C x F3(n) (auger/coulomb_dynamic.py, plasmon-pole estimate, 135 K);
  - optional: phonon-assisted Auger re-extrapolated at high density (auger/hd_refit.py -> results/auger_hd_factor.json), if present.
Everything else = the default. -> curves_gaps.npz (fold: CURVES=curves_gaps.npz TAG=_default_bs OUT_TAG=_gaps python chi2_diag.py)"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'tail'), HERE]
import compare_paula_recomputed as r  # noqa: E402
import default_profile as dp  # noqa: E402
RES = os.path.join(TOP, 'results')
r.pc.set_bgn(r.pc.BGN_DEFAULT)
C = r.auger_C(); tab = dp.default_table(r.ZG)
cur = {'this work': r.run('H4', tab, 'fp', C)}
for f in ('1',):                     # x2 bracket goes unstable (1 + v G chi -> 0, NaN) in the dilute 12-species gas: dropped
    fn = f'bgn_rpa_lfc{f}.json'
    if os.path.exists(os.path.join(RES, fn)):
        os.environ['BGN_JSON'] = fn; r.pc.set_bgn(r.pc.BGN_DEFAULT)
        cur[f'gap narrowing + local-field factor x{f}'] = r.run('H4', tab, 'fp', C)
        os.environ.pop('BGN_JSON'); r.pc.set_bgn(r.pc.BGN_DEFAULT)


def factor_law(rows, key):
    ln = np.log10([x['n'] for x in rows]); F = np.array([x[key] for x in rows])
    return lambda n: np.interp(np.log10(np.maximum(n, 1.0)), ln, F)


fd = os.path.join(RES, 'coulomb_dynamic.json')
if os.path.exists(fd):
    rows = [x for x in json.load(open(fd))['rows'] if x['T'] == 135]
    F3 = factor_law(rows, 'F3')
    cur['Auger: dynamically screened Coulomb factor'] = r.run('H4', tab, 'fp', lambda n: C(n) * F3(n))
fh = os.path.join(RES, 'auger_hd_factor.json')
if os.path.exists(fh):
    rows = json.load(open(fh))['rows']
    Fh = factor_law(rows, 'factor')
    cur['Auger: phonon-assisted part re-extrapolated (high density)'] = r.run('H4', tab, 'fp', lambda n: C(n) * Fh(n))
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_gaps.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:58s}', '/'.join(f'{np.interp(q, v, r.ZG):.3f}' for q in (0.1, 0.5, 0.9)))
