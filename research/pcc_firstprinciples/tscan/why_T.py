"""Why does the collection layer get deeper when colder? Start at T0 and change one ingredient at a time to its value at T1:
the statistics/thermal energy kT (cce T), hole mobility table, gap-narrowing table, Auger C(T). Law: env WHY_LAW (default 'abs' = the default Auger law with CE_SRC=3body). Also the D-fixed check (kT -> T1 with
mobility x T0/T1, so D = mu kT is unchanged). -> results/why_T.json"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pcc_vs_T as P
cm, dp, CF = P.cm, P.dp, P.CF


LAW = os.environ.get('WHY_LAW', 'abs')


def run_mix(Ts, Tm, Tb, Tc, law=None, mscale=1.0):
    law = law or LAW
    z, N = dp.default_table(P.Z)
    mob0, bgn0 = cm.mobility_p, cm.bgn_table
    P.set_T(Tm); mob = cm.mobility_p
    P.set_T(Tb); bgn = cm.bgn_table
    cm.mobility_p = lambda N_, T_=Ts: mscale * mob(N_)
    cm.bgn_table = lambda N_, T_=Ts: bgn(N_, Tb)
    try:
        phi = cm.cce('H4', P.Z, S_cm_s=cm.s_ohmic(Ts), T=Ts, C_auger=CF.laws()[law](float(Tc)), table=(z, N))
    finally:
        cm.mobility_p, cm.bgn_table = mob0, bgn0
    phi = np.maximum.accumulate(np.clip(np.asarray(phi), 0, 1))
    return [float(np.interp(q, phi, P.Z)) for q in (0.1, 0.5, 0.9)]


out = {}
for T0, T1 in ((135.0, 100.0), (135.0, 300.0)):
    base = run_mix(T0, T0, T0, T0)
    rows = {'all at %d K' % T0: base}
    rows['statistics (kT) -> %d K' % T1] = run_mix(T1, T0, T0, T0)
    rows['Dfixed: kT -> %d K, D unchanged' % T1] = run_mix(T1, T0, T0, T0, mscale=T0 / T1)
    rows['hole mobility -> %d K' % T1] = run_mix(T0, T1, T0, T0)
    rows['gap narrowing -> %d K' % T1] = run_mix(T0, T0, T1, T0)
    rows['Auger -> %d K' % T1] = run_mix(T0, T0, T0, T1)
    rows['all at %d K' % T1] = run_mix(T1, T1, T1, T1)
    out[f'{T0:.0f}->{T1:.0f}'] = rows
    for k, v in rows.items():
        print(f'{k:28s} 10/50/90 % at ' + '/'.join(f'{x:.2f}' for x in v))
    print()
json.dump(out, open(os.path.join(P.RES, 'why_T.json'), 'w'), indent=1)
