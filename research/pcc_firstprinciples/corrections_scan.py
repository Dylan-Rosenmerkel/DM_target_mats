"""Physically motivated corrections to the no-fit collection profile, each tied to a MEASUREMENT our calculation does not yet match.
  A: Auger temperature dependence: measured C is ~T-independent (Dziewior & Schmid 77-400 K) -> C(135 K) = 2.8e-31 (constant),
     instead of our computed 135/300 K ratio (0.56-0.71, under audit).
  M: minority-hole mobility anchored to the measured ~2x majority ratio at 300 K (del Alamo & Swanson), predict_cce 'fp_anchor300'.
  T: doping tail from P in-diffusion (Fair-Tsai, SIMS-calibrated; tail/p_tail.py) at 900 / 1000 C equivalent anneal.
Writes results/corrections_scan.json.
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'tail'))
import compare_paula_recomputed as r  # noqa: E402
from compare_paula import cm, pc, cross  # noqa: E402
import p_tail as P  # noqa: E402

pc.set_bgn(pc.BGN_DEFAULT); Cfp = r.auger_C()
p_cur = os.path.join(pc.ROOT, 'data', 'pcc', 'sims_back_P_digitized.json')
exp_tab = cm.sims_doping_table(r.lam_tail(p_cur, cm.SIMS_END_UM), z_grid=r.ZG)
zs, Ns = P.sims_in_si(p_cur, cm.D_STACK_UM, cm.SIMS_END_UM)
runs = json.load(open(os.path.join(HERE, 'results', 'p_tail.json')))['current']['runs']
def tail_tab(T):
    row = [x for x in runs if x['model'] == 'fair_tsai' and x['T_C'] == T and abs(x['Cs'] - float(Ns[0])) < 1e17][0]
    C = P.pdp.diffuse(T, row['t_min'], row['Cs'], 'fair_tsai', nt=400)
    Cj = np.where(P.zg <= zs[-1], np.exp(np.interp(P.zg, zs, np.log(Ns))), C)
    return (P.zg, np.maximum(Cj - cm.N_BULK, 1.0))
tabs = {'exp tail': exp_tab, 'diffusion tail 900 C': tail_tab(900), 'diffusion tail 1000 C': tail_tab(1000)}
tgt = np.array(cm.FE55_OUTER_UM)
out = {'fe55_outer_um': tgt.tolist(), 'rows': []}
for tname, tab in tabs.items():
    for aname, C in (('computed C(T)', Cfp), ('C T-independent', 2.8e-31)):
        for mname, mob in (('computed mobility', 'fp'), ('mobility anchored 300 K', 'fp_anchor300')):
            phi = r.run('H4', tab, mob, C)
            c = np.array(cross(r.ZG + cm.D_STACK_UM, phi))
            row = dict(tail=tname, auger=aname, mobility=mname, crossings_outer=c.tolist(),
                       intervals=[c[1] - c[0], c[2] - c[1]], rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))))
            out['rows'].append(row)
            print(f'{tname:22s} {aname:16s} {mname:24s} ' + '/'.join(f'{x:.2f}' for x in c) +
                  f'   intervals {row["intervals"][0]:.2f}/{row["intervals"][1]:.2f}   rms {row["rms_um"]:.2f}')
print('Fe-55 target             ', '/'.join(f'{x:.2f}' for x in tgt))
json.dump(out, open(os.path.join(HERE, 'results', 'corrections_scan.json'), 'w'), indent=1)
