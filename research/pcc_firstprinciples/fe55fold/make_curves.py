"""Our collection curves phi(z) for the Fe-55 spectrum forward fit (fe55fold/pcc_forward_fit.py, a read-only copy of the peer's
survey script with an added FIXED_SHIFT option). z_um = silicon depth from the poly/Si interface (outer depth - D_STACK_UM).
Writes fe55fold/curves.npz."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP); sys.path.insert(0, os.path.join(TOP, 'tail'))
import compare_paula_recomputed as r  # noqa: E402
import corrections_scan as cs  # noqa: E402  (builds the tables; prints its scan)
Cfp = cs.Cfp
import p_tail as P  # noqa: E402
def pure_tab(T):                     # the Fair-Tsai profile everywhere (smooth; fitted to the SIMS at 0.05-0.06 dex), no SIMS splice
    row = [x for x in cs.runs if x['model'] == 'fair_tsai' and x['T_C'] == T and abs(x['Cs'] - float(cs.Ns[0])) < 1e17][0]
    C = P.pdp.diffuse(T, row['t_min'], row['Cs'], 'fair_tsai', nt=400)
    return (P.zg, np.maximum(C - cs.cm.N_BULK, 1.0))
if __name__ == "__main__":
    cur = {
        'H4 diff 1000C smooth': r.run('H4', pure_tab(1000), 'fp', Cfp),
        'H4 diff 900C smooth': r.run('H4', pure_tab(900), 'fp', Cfp),
        'H4 exp tail (no-fit)': r.run('H4', cs.exp_tab, 'fp', Cfp),
        'H4 exp + C const + mu300': r.run('H4', cs.exp_tab, 'fp_anchor300', 2.8e-31),
        'H4 diff 900C': r.run('H4', cs.tabs['diffusion tail 900 C'], 'fp', Cfp),
        'H4 diff 1000C': r.run('H4', cs.tabs['diffusion tail 1000 C'], 'fp', Cfp),
        'H4 diff 900C + C + mu300': r.run('H4', cs.tabs['diffusion tail 900 C'], 'fp_anchor300', 2.8e-31),
        'H2 as Paula': r.run('H2', cs.exp_tab, 'arora', 2.8e-31),
        'H3 as Paula': r.run('H3', cs.exp_tab, 'arora', 2.8e-31),
        'H2 FD+Mott': r.run('H2fd', cs.exp_tab, 'arora', 2.8e-31),
        'H3 FD+Mott': r.run('H3fd', cs.exp_tab, 'arora', 2.8e-31),
    }
    phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])   # monotone for the quantile interp
    np.savez(os.path.join(HERE, 'curves.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
    for k, v in zip(cur, phi):
        print(k, [round(float(np.interp(q, v, r.ZG)), 2) for q in (0.1, 0.5, 0.9)])
