"""Dec 18 test (not a default): carry the MEASURED 300 K minority-hole lifetime and mobility of n+ Si over to 135 K.

At 300 K our model's hole lifetime (Auger + the empirical SRH term) is 0.60 +- 0.12 of the measured one (Swirhun et al. 1986, 1.4e19-
6.5e19) and our minority-hole mobility 1.18 +- 0.20 of it (calc/compare_minority_300K.py). Here the 135 K model is multiplied by the
measured/ours ratios at 300 K, as functions of N, from the del Alamo et al. fits (smooth, 1e17-1e20; the table agrees):
    1/tau_meas = 7.8e-13 N + 1.8e-31 N^2,  mu_meas = 130 + 370 / (1 + (N/8e17)^1.25).
Assumption: the 300 K ratio holds at 135 K. Uses outside measurements only, nothing from Fe-55. Variants: lifetime only, mobility
only, both. -> curves_anchor300.npz (fold: CURVES=curves_anchor300.npz TAG=_default_bs OUT_TAG=_anchor300 python chi2_diag.py)"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'tail'), HERE]
import compare_paula_recomputed as r  # noqa: E402
import default_profile as dp  # noqa: E402
cm, pc = r.cm, r.pc
ours = json.load(open(os.path.join(TOP, 'results', 'minority_300K.json')))['rows']['300']
lN = np.log10([x['N'] for x in ours])
rate_ours = np.array([1 / x['tau_total_s'] for x in ours]); mu_ours = np.array([x['mu_p'] for x in ours])
Ng = np.array([x['N'] for x in ours])
r_rate = (7.8e-13 * Ng + 1.8e-31 * Ng ** 2) / rate_ours            # measured / ours total recombination rate at 300 K
r_mu = (130 + 370 / (1 + (Ng / 8e17) ** 1.25)) / mu_ours
Rr = lambda N: np.interp(np.log10(np.maximum(N, 1.0)), lN, r_rate)   # held flat outside 1e18-3e20
Rm = lambda N: np.interp(np.log10(np.maximum(N, 1.0)), lN, r_mu)
pc.set_bgn(pc.BGN_DEFAULT)
C = r.auger_C(); tab = dp.default_table(r.ZG)


def run(tau=False, mob=False):
    pc.set_transport('fp', 'fossum')
    life0, mob0 = cm.lifetime_p, cm.mobility_p
    if tau:
        cm.lifetime_p = lambda n, N, C_auger=2.8e-31: life0(n, N, C_auger) / Rr(N)
    if mob:
        cm.mobility_p = lambda N, T_=135.0: mob0(N, T_) * Rm(N)
    try:
        return np.asarray(cm.cce('H4', r.ZG, S_cm_s=cm.s_ohmic(r.T), T=r.T, C_auger=C, table=tab))
    finally:
        cm.lifetime_p, cm.mobility_p = life0, mob0
        pc.set_transport()


cur = {'this work': run(), 'lifetime x (measured/ours at 300 K)': run(tau=True),
       'mobility x (measured/ours at 300 K)': run(mob=True), 'both': run(tau=True, mob=True)}
phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
np.savez(os.path.join(HERE, 'curves_anchor300.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
print('rate ratio at 1e19/3e19/1e20:', np.round(Rr(np.array([1e19, 3e19, 1e20])), 2), ' mobility ratio:', np.round(Rm(np.array([1e19, 3e19, 1e20])), 2))
for k, v in zip(cur, phi):
    print(f'{k:42s}', '/'.join(f'{np.interp(q, v, r.ZG):.3f}' for q in (0.1, 0.5, 0.9)))
