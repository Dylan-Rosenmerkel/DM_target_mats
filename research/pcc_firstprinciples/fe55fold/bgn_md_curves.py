"""Default collection curve with and without the multi-donor (beyond first order in N) hole term of the band-gap narrowing
(bgn/bgn_multidonor.py; predict_cce.set_bgn('rpa_md')). Everything else = the default.
    python bgn_md_curves.py  -> curves_bgnmd.npz  (fold with FIT_TAG=_bgnmd_bs)"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'tail'), HERE]
import compare_paula_recomputed as r  # noqa: E402
import default_profile as dp  # noqa: E402
C = r.auger_C()
tab = dp.default_table(r.ZG)
cur = {}
for name, key in (('default BGN (rpa)', r.pc.BGN_DEFAULT), ('BGN + multi-donor hole term', r.pc.BGN_DEFAULT + '_md')):
    r.pc.set_bgn(key)
    cur[name] = r.run('H4', tab, 'fp', C)
r.pc.set_bgn(r.pc.BGN_DEFAULT)
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_bgnmd.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:32s}', '/'.join(f'{np.interp(q, v, r.ZG):.3f}' for q in (0.1, 0.5, 0.9)))
