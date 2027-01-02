"""Why does the new default (old-CCD tail) start too low (first ~1 um, where our own SIMS covers the profile)? One knob at a
time on the default profile. -> deep/curves_start.npz"""
import os, sys, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
with contextlib.redirect_stdout(io.StringIO()):
    import scan as S
import compare_paula_recomputed as r  # noqa: E402
cm, pc, dp = S.cm, S.pc, S.dp
pc.PA_SOURCE = 'bk'; Cbk = r.auger_C(); pc.PA_SOURCE = 'ours'
cur = {'default': S.run()}
cur['Auger: Bushick-Kioupakis T law'] = S.run(C=Cbk)
cur['Auger x0.7'] = S.run(C=lambda n: 0.7 * S.C0(n))
cur['Auger x0.5'] = S.run(C=lambda n: 0.5 * S.C0(n))
for b in ('rpa_ema', 'jellium'):
    cur[f'gap narrowing {b}'] = S.run(bgn=b)
cur['SRH off'] = S.run(srh=0.0)
s0 = cm.s_ohmic
for f in (0.1, 0.01):
    cm.s_ohmic = lambda T=135.0, f=f: f * s0(T)
    cur[f'contact recombination x{f:g}'] = S.run()
cm.s_ohmic = s0
for sg in (0.0, 0.12):
    cur[f'SIMS smoothing {sg:g} um'] = S.run(tab=dp.default_table(S.Z, sigma_um=sg))
st0 = pc.set_transport
def st_scaled(mob='arora', srh='fossum', T=135.0, f=1.3):
    st0(mob, srh, T)
    if mob != 'arora':
        m0 = cm.mobility_p; cm.mobility_p = lambda *a, **k: f * np.asarray(m0(*a, **k))
for f in (1.3, 0.77):
    pc.set_transport = lambda mob='arora', srh='fossum', T=135.0, f=f: st_scaled(mob, srh, T, f)
    cur[f'hole mobility x{f:g}'] = S.run()
pc.set_transport = st0; pc.set_transport()
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_start.npz'), z_um=S.Z, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:34s}', '/'.join(f'{np.interp(q, v, S.Z):.2f}' for q in (0.1, 0.3, 0.5, 0.9)))
