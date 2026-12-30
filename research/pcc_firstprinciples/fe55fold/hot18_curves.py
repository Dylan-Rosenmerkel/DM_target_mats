"""Dec 18: direct Auger from the 18-function Wannier model (m_l 0.995) instead of the 8-function production model (m_l 0.64).
C_var(n) = C_default(n) x [C_dir,18(n) + C_pa(n)] / [C_dir,8(n) + C_pa(n)] at 135 K, both from tscan/ctn_fit.py fits
(results/auger_ctn_fit.json and auger_ctn_fit_hot18.json); the three-body factor multiplies both and cancels.
Also the combination with the high-density phonon-assisted refit (results/auger_hd_factor.json).
-> curves_hot18.npz (fold: CURVES=curves_hot18.npz TAG=_default_bs OUT_TAG=_hot18 python chi2_diag.py)"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'tail'), os.path.join(TOP, 'tscan'), HERE]
import compare_paula_recomputed as r  # noqa: E402
import default_profile as dp  # noqa: E402
import ctn_fit as CF  # noqa: E402
RES = os.path.join(TOP, 'results'); T = 135.0
r.pc.set_bgn(r.pc.BGN_DEFAULT)
C = r.auger_C(); tab = dp.default_table(r.ZG)
F8 = json.load(open(os.path.join(RES, 'auger_ctn_fit_8wf.json'))); F18 = json.load(open(os.path.join(RES, 'auger_ctn_fit_hot18.json')))
assert F8['pa']['p'] == F18['pa']['p']


def part(F, kind, n):
    n = np.clip(np.atleast_1d(np.asarray(n, float)), 1e18, 2e20)
    return np.exp(CF.design(np.full_like(n, T), n) @ np.array(F[kind]['p']))


def ratio(n):
    sh = np.shape(n)
    out = (part(F18, 'direct', n) + part(F8, 'pa', n)) / (part(F8, 'direct', n) + part(F8, 'pa', n))
    return out.reshape(sh)


rows = json.load(open(os.path.join(RES, 'auger_hd_factor.json')))['rows']
ln = np.log10([x['n'] for x in rows]); Fh = np.array([x['factor'] for x in rows])
hd = lambda n: np.interp(np.log10(np.maximum(n, 1.0)), ln, Fh)
cur = {'this work': r.run('H4', tab, 'fp', C),
       'Auger: direct from the 18-function model': r.run('H4', tab, 'fp', lambda n: C(n) * ratio(n)),
       'Auger: 18-function direct + high-density refit': r.run('H4', tab, 'fp', lambda n: C(n) * ratio(n) * hd(n))}
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_hot18.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
for nn in (1e18, 1e19, 3e19, 1e20, 2e20):
    print(f'n {nn:.0e}: factor on C {float(ratio(np.array([nn]))[0]):.3f}')
for k, v in zip(cur, phi):
    print(f'{k:50s}', '/'.join(f'{np.interp(q, v, r.ZG):.3f}' for q in (0.1, 0.5, 0.9)))
