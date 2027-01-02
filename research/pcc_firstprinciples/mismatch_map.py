"""Where in the back layer, and through which physics, would the model have to change to reproduce the Fe-55 shape?
One doping band at a time (smooth Gaussian weight in log10 N): (L) lifetime x 1/3 (more recombination), (G) gap narrowing x 1.1
(stronger outward pull where the narrowing changes). Default model: no-fit H4 (first-principles inputs, exponential tail).
Wanted shift (Fe-55 - model): +0.11 / +0.33 / -0.12 um. Writes results/mismatch_map.json."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import compare_paula_recomputed as r  # noqa: E402
from compare_paula import cm, pc, cross  # noqa: E402
pc.set_bgn(pc.BGN_DEFAULT); Cfp = r.auger_C()
tab = cm.sims_doping_table(r.lam_tail(os.path.join(pc.ROOT, 'data', 'pcc', 'sims_back_P_digitized.json'), cm.SIMS_END_UM),
                           z_grid=r.ZG)
z = r.ZG; N = cm.doping(z, table=tab)
base = np.array(cross(z + cm.D_STACK_UM, r.run('H4', tab, 'fp', Cfp)))
tgt = np.array(cm.FE55_OUTER_UM)
bands = [20.0, 19.5, 19.0, 18.5, 18.0, 17.5, 17.0]
L0, B0 = cm.lifetime_p, cm.bgn_table
w = lambda NN, c: np.exp(-0.5 * ((np.log10(np.maximum(NN, 1.0)) - c) / 0.25) ** 2)
out = {'base': base.tolist(), 'wanted': (tgt - base).tolist(), 'bands': []}
print('model', '/'.join(f'{x:.2f}' for x in base), ' wanted shift', '/'.join(f'{x:+.2f}' for x in tgt - base))
for c in bands:
    zc = float(np.interp(-c, -np.log10(N), z))
    row = {'log10N': c, 'z_si_um': zc}
    for kind in ('lifetime x1/3', 'gap narrowing x1.1'):
        if kind.startswith('life'):
            pc.set_transport('fp', 'fossum'); Lf = cm.lifetime_p
            cm.lifetime_p = lambda n, NN, C=2.8e-31, _c=c, _L=Lf: _L(n, NN, C) / (1 + 2 * w(NN, _c))
            phi = np.asarray(cm.cce('H4', z, S_cm_s=cm.s_ohmic(135.), T=135., C_auger=Cfp, table=tab))
            pc.set_transport()
        else:
            Bf = cm.bgn_table
            cm.bgn_table = lambda NN, T=135.0, _c=c, _B=Bf: _B(NN, T) * (1 + 0.1 * w(NN, _c))
            phi = r.run('H4', tab, 'fp', Cfp)
            cm.bgn_table = Bf
        d = np.array(cross(z + cm.D_STACK_UM, phi)) - base
        row[kind] = d.tolist()
    out['bands'].append(row)
    print(f'N ~ 1e{c:.1f} (at {zc:.2f} um in Si):  lifetime/3 ' + '/'.join(f'{x:+.2f}' for x in row['lifetime x1/3'])
          + '   gap x1.1 ' + '/'.join(f'{x:+.2f}' for x in row['gap narrowing x1.1']))
cm.lifetime_p, cm.bgn_table = L0, B0
json.dump(out, open(os.path.join(HERE, 'results', 'mismatch_map.json'), 'w'), indent=1)
