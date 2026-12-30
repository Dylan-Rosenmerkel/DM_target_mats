"""Dec 19: band-gap-narrowing slope x0.9 / x1.1 (the budget's 1-sigma rows) folded into the Fe-55 comparison, to compare their chi2
with the non-parabolic band (nonpar_curves.py). -> curves_slope.npz (fold: CURVES=curves_slope.npz TAG=_default_bs OUT_TAG=_slope)"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'tail'), HERE]
import compare_paula_recomputed as r  # noqa: E402
import default_profile as dp  # noqa: E402
r.pc.set_bgn(r.pc.BGN_DEFAULT)
C = r.auger_C(); tab = dp.default_table(r.ZG)
cur = {'this work': r.run('H4', tab, 'fp', C)}
bt = r.pc.cm.bgn_table
for f in (0.9, 1.1):
    r.pc.cm.bgn_table = lambda N, T=135.0, f=f: f * bt(N, T)
    cur[f'gap narrowing slope x{f:g}'] = r.run('H4', tab, 'fp', C)
r.pc.cm.bgn_table = bt
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_slope.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:40s}', '/'.join(f'{np.interp(q, v, r.ZG):.3f}' for q in (0.1, 0.5, 0.9)))
