"""'This work' on the default profile (our SIMS where measured, then our own P in-diffusion at 1050 C; tail/default_profile.py),
the previous default (old-CCD EAG tail shape) for comparison, and Paula's corrected-model ladder on the same new profile.
Writes curves_default.npz for the Fe-55 fold (FIT_TAG=_default_bs)."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'tail'), HERE]
import compare_paula_recomputed as r  # noqa: E402
import default_profile as dp  # noqa: E402
r.pc.set_bgn(r.pc.BGN_DEFAULT)
C = r.auger_C()
tab = dp.default_table(r.ZG)
steps = {
    'this work': ('H4', 'fp', C, tab),
    'previous default (old-CCD EAG tail shape)': ('H4', 'fp', C, dp.default_table(r.ZG, tail='eag')),
    'H2 corrected (FD+Mott)': ('H2fd', 'arora', 2.8e-31, tab),
    'H3 corrected (FD+Mott)': ('H3fd', 'arora', 2.8e-31, tab),
    '+ our gap narrowing': ('H4', 'arora', 2.8e-31, tab),
    '+ our Auger C(T,n)': ('H4', 'arora', C, tab),
    'H2 corrected + our mobility': ('H2fd', 'fp', 2.8e-31, tab),
    'H2 corrected + our Auger': ('H2fd', 'arora', C, tab),
}
cur = {k: r.run(m, t, mob, c) for k, (m, mob, c, t) in steps.items()}
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_default.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
for k, v in zip(cur, phi):
    print(f'{k:42s}', '/'.join(f'{np.interp(q, v, r.ZG):.2f}' for q in (0.1, 0.5, 0.9)))
