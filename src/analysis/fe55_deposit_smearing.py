"""Fe-55 is not a point deposit: how much does the photoelectron + Auger smear the measured back-contact collection profile? (2026-11-26)

A 5.9 keV X-ray absorbed in Si at depth z0 (below the Si surface) ejects a K-shell photoelectron of 5.895 - 1.839 = 4.06 keV
(range ~0.3 um); the K vacancy relaxes by a KLL Auger electron of ~1.6 keV (fluorescence yield 4.7 %: the 1.74 keV Si K-alpha is
ignored here) plus ~0.2 keV of local L-shell relaxation deposited at z0. Electrons are followed with the Joy single-scattering MC
(dmtargets.electron_mc), isotropic emission; the dead backside stack (oxides + poly, D_STACK_UM = 1.45 um from the SIMS; 3.3 um
until 2026-12-14; no collection, z' < 0) can absorb or let them escape. The Gumbel goes through the Fe-55 points, which count from
the outer surface: FE55_SI_UM = 0.25/1.65/2.55 um in z'.
The Fe-55 PCC fit measures eta_eff(z0) = < sum_i E_i eta(z_i) > / 5.895 keV, not eta(z0). This script computes eta_eff for the
candidate profiles (Gumbel fit; our H1, H2) and reports how the onset is changed: the fitted profile is a smeared version of the
true one, most strongly where eta is small.
Output: data/pcc/fe55_deposit_smearing.json.
"""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
from dmtargets.electron_mc import track                       # noqa: E402
from dmtargets.pcc_background import gumbel_profile           # noqa: E402
from dmtargets.cce_models import D_STACK_UM, FE55_SI_UM   # noqa: E402
rng = np.random.default_rng(55)
NEV = int(os.environ.get('NEV', 400)); T_DEAD = D_STACK_UM
g = gumbel_profile(*FE55_SI_UM)
cm = json.load(open(os.path.join(R, 'data', 'pcc', 'cce_models.json'))); zc = np.array(cm['z_um'])
PROF = {'gumbel': lambda z: 1 - np.exp(-np.exp((z - g['mu']) / g['beta'])),
        'H1_ours': lambda z, _p=np.array(cm['cce']['H1']): np.interp(z, zc, _p, right=1.0),
        'H2_ours': lambda z, _p=np.array(cm['cce']['H2']): np.interp(z, zc, _p, right=1.0)}
E_PE, E_AUG, E_LOC = 4.056, 1.60, 0.239                        # keV; sum = 5.895
z0s = np.concatenate([np.linspace(0.0, 1.0, 21), np.linspace(1.2, 6.0, 25)])
out = dict(z0_um=z0s.tolist(), eta={}, eta_eff={}, n_events=NEV)
acc = {p: [] for p in PROF}
for z0 in z0s:
    s = {p: 0.0 for p in PROF}
    for _ in range(NEV):
        zs, es = [np.array([z0])], [np.array([E_LOC * 1000.0])]
        for E in (E_PE, E_AUG):
            z, e, _ = track(E, z0, rng.uniform(-1, 1), rng, t_dead=T_DEAD, max_steps=20000)
            zs.append(z); es.append(e)
        z = np.concatenate(zs); e = np.concatenate(es)
        for p, f in PROF.items():
            s[p] += float((e * np.where(z < 0, 0.0, f(z))).sum())
    for p in PROF:
        acc[p].append(s[p] / (NEV * 5895.0))
    print(f'z0 {z0:4.2f} um: ' + '  '.join(f'{p} eta {PROF[p](z0):.2e} -> eff {acc[p][-1]:.2e}' for p in PROF), flush=True)
for p, f in PROF.items():
    out['eta'][p] = [float(f(z)) for z in z0s]; out['eta_eff'][p] = acc[p]
json.dump(out, open(os.path.join(R, 'data', 'pcc', 'fe55_deposit_smearing.json'), 'w'), indent=1)
