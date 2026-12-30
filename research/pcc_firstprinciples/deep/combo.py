"""Diagnostic (NOT a default): can a gentler tail past the SIMS plus a different Auger level reproduce the data's shape?
Grid: exponential tail e-fold 0.30/0.35/0.40 um x Auger 0.5/0.7/1.0 x our C(T,n). -> deep/curves_combo.npz"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import tail_slopes as TS  # noqa: E402  (reuses its tables; also rewrites curves_tails.npz)
S = TS.S
cur = {}
for lam in (0.30, 0.35, 0.40):
    for f in (0.5, 0.7, 1.0):
        cur[f'tail {lam:.2f} um, Auger x{f:g}'] = S.run(tab=TS.exp_tab(lam), C=lambda n, f=f: f * S.C0(n))
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_combo.npz'), z_um=S.Z, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:28s}', '/'.join(f'{np.interp(q, v, S.Z):.2f}' for q in (0.1, 0.5, 0.9)))
