"""Doping-tail family for the Fe-55 fold: the borrowed old-CCD EAG shape (current default) against our own phosphorus in-diffusion
calculation (Fair-Tsai, calibrated to OUR SIMS only) at every equivalent anneal temperature that fits that SIMS (950-1050 C at
0.05-0.06 dex; 900 C at 0.08 dex shown for context). The anneal temperature is NOT chosen with the Fe-55 data: the independent
check is the EAG 2019 benchmark (calibrate on N >= 3e19, predict the measured deep tail); it prefers 1050 C.
Everything else = the default (three-body Auger, first-principles BGN/mobility/statistics).
    python tail_family.py  -> curves_tailfam.npz  (fold with FIT_TAG=_tailfam_bs)"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'tail'), HERE]
import compare_paula_recomputed as r  # noqa: E402
import default_profile as dp  # noqa: E402
r.pc.set_bgn(r.pc.BGN_DEFAULT)
C = r.auger_C()
steps = {'EAG old-CCD shape (previous default)': dp.default_table(r.ZG, tail='eag')}
for T in (900, 950, 1000, 1050):
    steps[f'P diffusion {T} C' + (' (default)' if T == dp.T_C else '')] = dp.default_table(r.ZG, T=T, tail='fair_tsai')
cur = {k: r.run('H4', t, 'fp', C) for k, t in steps.items()}
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_tailfam.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:32s}', '/'.join(f'{np.interp(q, v, r.ZG):.2f}' for q in (0.1, 0.5, 0.9)))
