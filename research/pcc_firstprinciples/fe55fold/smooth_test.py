"""Kink test: SIMS smoothed in log N (Gaussian sigma) + 1000 C Fair-Tsai tail beyond the SIMS; curves -> curves_smooth.npz."""
import os, sys
import numpy as np
from scipy.ndimage import gaussian_filter1d
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(TOP, 'tail')); sys.path.insert(0, HERE)
import compare_paula_recomputed as r  # noqa: E402
import corrections_scan as cs  # noqa: E402
import make_curves as mc  # noqa: E402
P = cs.P
zt, Nt = mc.pure_tab(1000)
def sm_tab(sig):
    dz = cs.zs[1] - cs.zs[0]
    lN = gaussian_filter1d(np.log(cs.Ns), sig / dz, mode='nearest') if sig > 0 else np.log(cs.Ns)
    m = zt > cs.zs[-1]
    # join: scale the tail to the smoothed SIMS end, so the profile is continuous
    k = np.exp(lN[-1]) / np.interp(cs.zs[-1], zt, Nt)
    z = np.concatenate([cs.zs, zt[m]]); N = np.concatenate([np.exp(lN), Nt[m] * k])
    return (z, np.maximum(N - cs.cm.N_BULK, 1.0))
cur = {f'1000C tail, SIMS smoothed {s:.2f} um': r.run('H4', sm_tab(s), 'fp', cs.Cfp) for s in (0.0, 0.03, 0.06, 0.1)}
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_smooth.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    g = np.gradient(v, r.ZG)
    print(k, [round(float(np.interp(q, v, r.ZG)), 2) for q in (.1, .5, .9)], 'slopes', [round(float(g[np.searchsorted(r.ZG, x)]), 2) for x in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.6)])
