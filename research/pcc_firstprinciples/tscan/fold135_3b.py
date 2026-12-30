"""Auger at 135 K with the full three-body Coulomb factor g3 (auger/coulomb_3body.py) vs the pair models -> tscan/curves_135_3b.npz"""
import os, sys, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(TOP, 'deep')]
with contextlib.redirect_stdout(io.StringIO()):
    import scan as S
import ctn_fit as CF
LI, B3 = CF.laws(src='lindhard'), CF.laws(src='3body')
cur = {'default: calc x e-h attraction (Lindhard)': S.run(C=LI['abs'](135.0)),
       'calc x full three-body factor': S.run(C=B3['abs'](135.0)),
       'measured 300 K x three-body T law': S.run(C=B3['anch'](135.0)),
       'calc x e-h x e-e (pair model, wrong)': S.run(C=LI['abs_ee'](135.0))}
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_135_3b.npz'), z_um=S.Z, names=np.array(list(cur)), phi=phi)
n = np.array([1e18, 1e19, 1e20])
for T in (135.0, 300.0):
    print(f'T={T:.0f}: calc x g3 at 1e18/1e19/1e20 =', ' '.join(f'{c:.2e}' for c in B3['abs'](T)(n)),
          '| calc x g_eh:', ' '.join(f'{c:.2e}' for c in LI['abs'](T)(n)))
for k, v in zip(cur, phi):
    print(f'{k:45s}', '/'.join(f'{np.interp(q, v, S.Z):.2f}' for q in (0.1, 0.5, 0.9)))
