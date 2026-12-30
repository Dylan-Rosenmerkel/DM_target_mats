"""From Paula's corrected models to ours, one ingredient at a time, on the SAME doping profile as 'this work' (SIMS smoothed
0.06 um + 1000 C tail). Writes curves_ladder.npz for the Fe-55 fold."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(TOP, 'tail')); sys.path.insert(0, HERE)
import compare_paula_recomputed as r  # noqa: E402
import smooth_test as st  # noqa: E402
cs = st.cs; tab = st.sm_tab(0.06); C = cs.Cfp
steps = {
    'H2 corrected (FD+Mott)': ('H2fd', 'arora', 2.8e-31),
    'H3 corrected (FD+Mott)': ('H3fd', 'arora', 2.8e-31),
    '+ our gap narrowing': ('H4', 'arora', 2.8e-31),
    '+ our Auger C(T,n)': ('H4', 'arora', C),
    '+ our hole mobility (= this work)': ('H4', 'fp', C),
    'H2 corrected + our mobility': ('H2fd', 'fp', 2.8e-31),
    'H2 corrected + our Auger': ('H2fd', 'arora', C),
}
cur = {k: r.run(m, tab, mob, c) for k, (m, mob, c) in steps.items()}
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_ladder.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
