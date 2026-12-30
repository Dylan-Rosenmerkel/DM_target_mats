"""Why does our collection curve rise too fast beyond ~1-1.5 um? One physics knob at a time, on the default profile (SIMS + 1000 C
tail), our full model (H4, fp mobility, our Auger C(T,n), Fossum SRH). Curves -> deep/curves_scan.npz for the Fe-55 fold.

Knobs:
- deep boundary: the solver puts phi = 1 where N < 1e15 (z_end). Variants: z_end at N < 1e13, and a depleted-bulk drift region
  beyond the tail with the back-side field E_b from the peer's Fe-55 width-depth fit (sigma^2 = -A ln(1 - B z): E = 2 (kT/q) /
  (d sigma^2/dz) = 45 V/cm at the back, drift length kT/qE = 2.6 um), phi = 1 only 30 um into the bulk.
- SRH (empirical Fossum, 300 K calibration, tau = 1e-5 s / (1 + N/5e16)): x0.1, x10, off.
- Auger: x0.5, x2.
- tail anneal 950 / 1050 C (both fit the SIMS).
- gap narrowing: other computed variants (rpa_ema, jellium).
- mobility: arora (majority) for comparison.
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'tail'), os.path.join(TOP, 'auger')]
import compare_paula_recomputed as r  # noqa: E402
from compare_paula import cm, pc  # noqa: E402
import default_profile as dp  # noqa: E402
T = 135.0; KT = 8.617333e-5 * T
pc.set_bgn(pc.BGN_DEFAULT)
C0 = r.auger_C()
Z = np.linspace(0, 40, 8001)                                  # deep grid (um below the poly/Si interface)
tab0 = dp.default_table(Z)
_life0, _lp0 = cm.lifetime_p, cm.log_p0


def run(tab=tab0, C=C0, mob='fp', z_end=None, srh=1.0, field=None, bgn=None):
    if bgn: pc.set_bgn(bgn)
    pc.set_transport(mob, 'fossum')
    life_fp = cm.lifetime_p
    if srh != 1.0:
        def life(n, N, C_auger=2.8e-31):
            c = C_auger(n) if callable(C_auger) else C_auger
            s = 0.0 if srh == 0 else (1 + N / 5e16) / (1e-5 * srh)
            return 1.0 / (c * n ** 2 + s)
        cm.lifetime_p = life
    if field is not None:                                     # depleted bulk beyond the tail: drift toward the front
        Ndep, E_Vcm = field
        def lp(model, z, T=T, **dop):
            out = _lp0(model, z, T, **dop)
            N = cm.doping(z, **dop); deep = N < Ndep
            if deep.any():
                i0 = np.argmax(deep); z0 = z[i0]
                out = out.copy(); out[deep] = out[i0] + E_Vcm / KT * (z[deep] - z0) * 1e-4   # (V/cm)/(V) * um * 1e-4 cm/um
            return out
        cm.log_p0 = lp
    try:
        phi = cm.cce('H4', Z, S_cm_s=cm.s_ohmic(T), T=T, C_auger=C, table=tab, z_end=z_end)
    finally:
        cm.lifetime_p = _life0; cm.log_p0 = _lp0; pc.set_transport(); pc.set_bgn(pc.BGN_DEFAULT)
    return np.asarray(phi)


def zN(tab, Nlim):
    z, N = tab; return float(z[np.argmax(N + cm.N_BULK < Nlim)])


cur = {'base (phi=1 at N<1e15)': run()}
cur['phi=1 at N<1e13'] = run(z_end=zN(tab0, 1e13))
cur['depleted bulk, E=45 V/cm'] = run(z_end=30.0, field=(1e13, 45.0))
cur['depleted bulk, E=15 V/cm'] = run(z_end=30.0, field=(1e13, 15.0))
for f in (0.1, 10.0, 0.0):
    cur[f'SRH lifetime x{f:g}' if f else 'SRH off'] = run(srh=f)
for f in (0.5, 2.0):
    cur[f'Auger x{f:g}'] = run(C=lambda n, f=f: f * C0(n))
for Tc in (950, 1050):
    cur[f'tail {Tc} C'] = run(tab=dp.default_table(Z, T=Tc))
for b in ('rpa_ema', 'jellium'):
    cur[f'gap narrowing {b}'] = run(bgn=b)
cur['Arora mobility'] = run(mob='arora')
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_scan.npz'), z_um=Z, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:28s}', '/'.join(f'{np.interp(q, v, Z):.2f}' for q in (0.1, 0.5, 0.9)), '  z_end', end='\n')
