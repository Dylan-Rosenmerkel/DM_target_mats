"""How much does the Auger temperature law move the collection curve? Same profile/mobility/SRH/BGN as the default; only
C(135 K, n) changes. C(135, n) = 2.8e-31 x [our direct + PA](135, n) / [our direct + PA](300) (BK counting), except 'flat'.
-> deep/curves_auger.npz (fold with fe55fold/pcc_forward_fit.py PHYS_CCE=...)."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import scan as S  # noqa: E402
import compare_paula_recomputed as r  # noqa: E402
pc = S.pc
laws = {}
pc.PA_SOURCE = 'ours'; laws['ours: PA 2.51 / 3.21 (converged 300 K)'] = r.auger_C()
orig = pc.pa_ours
pc.pa_ours = lambda: {135.0: 2 * 2.51e-32, 300.0: 2 * 4.25e-32}
laws['ours: PA 2.51 / 4.25 (older 300 K run)'] = r.auger_C()
pc.pa_ours = lambda: {135.0: 2 * 3.21e-32, 300.0: 2 * 3.21e-32}
laws['ours, PA held at its 300 K value'] = r.auger_C()
pc.pa_ours = orig
pc.PA_SOURCE = 'bk'; laws['Bushick-Kioupakis PA law'] = r.auger_C(); pc.PA_SOURCE = 'ours'
laws['flat 2.8e-31 (Dziewior-Schmid ~T-indep.)'] = lambda n: 2.8e-31 + 0 * np.asarray(n, float)
cur, Cs = {}, {}
for k, C in laws.items():
    Cs[k] = [float(C(n)) for n in (1e18, 1e19, 1e20)]
    cur[k] = S.run(C=C)
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_auger.npz'), z_um=S.Z, names=np.array(list(cur)), phi=phi,
         C=np.array([Cs[k] for k in cur]))
for k, v in zip(cur, phi):
    print(f'{k:44s} C(1e18,1e19,1e20)=', ' '.join(f'{c:.2e}' for c in Cs[k]), ' 10/50/90:',
          '/'.join(f'{np.interp(q, v, S.Z):.2f}' for q in (0.1, 0.5, 0.9)))
