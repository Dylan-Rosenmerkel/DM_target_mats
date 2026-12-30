"""PRELIMINARY (partial C(T,n) map): the calculated Auger laws at 135 K on the default profile -> tscan/curves_135.npz"""
import os, sys, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(TOP, 'deep')]
with contextlib.redirect_stdout(io.StringIO()):
    import scan as S
import ctn_fit as CF
L = CF.laws()
cur = {'default (measured 300 K x our old ratio)': S.run(),
       'calculated + Coulomb enhancement (no measured input)': S.run(C=L['abs'](135.0)),
       'measured 300 K x calculated T dependence (same n)': S.run(C=L['anch'](135.0)),
       'calculated, no enhancement': S.run(C=L['calc'](135.0))}
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_135.npz'), z_um=S.Z, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:55s}', '/'.join(f'{np.interp(q, v, S.Z):.2f}' for q in (0.1, 0.5, 0.9)))
