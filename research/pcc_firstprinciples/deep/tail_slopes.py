"""What tail beyond the end of the SIMS do the Fe-55 data want? The smoothed SIMS (default_profile) continued by
(a) an exponential of e-fold length lam (0.20-0.50 um), (b) Fair-Tsai at 900-1050 C. Our full model otherwise. -> deep/curves_tails.npz"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [HERE, TOP, os.path.join(TOP, 'tail')]
import scan as S  # noqa: E402  (also writes curves_scan.npz)
import default_profile as dp  # noqa: E402
from scipy.ndimage import gaussian_filter1d
zs, Ns = dp.sims_in_si(); lN = gaussian_filter1d(np.log(Ns), 0.06 / (zs[1] - zs[0]), mode='nearest')
def exp_tab(lam):
    zt = S.Z[S.Z > zs[-1]]
    z = np.r_[zs, zt]; N = np.r_[np.exp(lN), np.exp(lN[-1]) * np.exp(-(zt - zs[-1]) / lam)]
    return z, np.maximum(N - S.cm.N_BULK, 1.0)
cur = {f'exp tail {lam:.2f} um': S.run(tab=exp_tab(lam)) for lam in (0.20, 0.25, 0.30, 0.35, 0.40, 0.50)}
for Tc in (900, 950, 1000, 1050):
    cur[f'Fair-Tsai {Tc} C'] = S.run(tab=dp.default_table(S.Z, T=Tc))
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_tails.npz'), z_um=S.Z, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:22s}', '/'.join(f'{np.interp(q, v, S.Z):.2f}' for q in (0.1, 0.5, 0.9)))
# local e-fold length of the Fair-Tsai tails just past the SIMS end
for Tc in (900, 950, 1000, 1050):
    z, N = dp.default_table(S.Z, T=Tc); m = (z > zs[-1]) & (N > 1e17)
    print(Tc, 'C: e-fold length 1e19->1e18 region', [round(float(-1 / np.polyfit(z[m & (N < hi) & (N > hi / 10)], np.log(N[m & (N < hi) & (N > hi / 10)]), 1)[0]), 3) for hi in (3e19, 3e18)])
