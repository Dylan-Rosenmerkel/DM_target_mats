"""Auger laws at 135 K with Thomas-Fermi vs Lindhard (q-dependent) Coulomb enhancement, on the default profile -> tscan/curves_135_lind.npz"""
import os, sys, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(TOP, 'deep')]
with contextlib.redirect_stdout(io.StringIO()):
    import scan as S
import ctn_fit as CF
TF, LI = CF.laws(src='tf'), CF.laws(src='lindhard')
cur = {'default (measured 300 K x our old ratio)': S.run(),
       'calc x g_eh (TF)': S.run(C=TF['abs'](135.0)),
       'calc x g_eh (Lindhard)': S.run(C=LI['abs'](135.0)),
       'calc x g_eh g_ee (TF)': S.run(C=TF['abs_ee'](135.0)),
       'calc x g_eh g_ee (Lindhard)': S.run(C=LI['abs_ee'](135.0)),
       'measured 300 K x calc T law (Lindhard, eeh)': S.run(C=LI['anch_ee'](135.0))}
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_135_lind.npz'), z_um=S.Z, names=np.array(list(cur)), phi=phi)
n = np.array([1e18, 1e19, 1e20])
for nm, L in (('TF', TF), ('Lindhard', LI)):
    for k in ('abs', 'abs_ee', 'anch_ee'):
        print(nm, k, 'C(135K) at 1e18/1e19/1e20 =', ' '.join(f'{c:.2e}' for c in L[k](135.0)(n)))
for k, v in zip(cur, phi):
    print(f'{k:50s}', '/'.join(f'{np.interp(q, v, S.Z):.2f}' for q in (0.1, 0.5, 0.9)))
