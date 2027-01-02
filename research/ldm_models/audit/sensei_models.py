"""Existing-data comparison curves for the report's models from SENSEI data, computed with the same recast machinery as
validation_recasts.py (no published curve exists in machine-readable form for these models).

  SENSEI at SNOLAB 2023 (arXiv:2312.13342, Table 1 combined data, 2-10 e-; toy-MC likelihood): validation_recasts reproduces
      SENSEI's published heavy-mediator curve to 0.7-1.7 above 10 MeV (2-5 below, QEdark vs QCDark2 band structures).
  SENSEI@MINOS 2020 (arXiv:2004.11378, Table I rate limits, step ionisation, SENSEI halo): the data set Gu, Wu & Zhu
      (arXiv:2203.06664) used for the first eV-splitting inelastic-DM limits; computed here only as a check against their number
      (~1e-38 cm^2 at 10 MeV, delta = -10 eV, read off their Fig. 3).
Models: inelastic DM (exothermic delta = -5, -10, -20 eV; f*sigma_e) and electric-dipole DM (sigma_e with |F|^2 = (q0/q)^2).
Output: audit/sensei_models.json
Run: python research/ldm_models/audit/sensei_models.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
sys.argv = sys.argv[:1]
from ldm import core, inelastic as I   # noqa: E402
import validation_recasts as V   # noqa: E402
from ldm import massgrid as MG   # noqa: E402

MASSES = np.geomspace(0.3, 1000.0, 21)


def snolab(E, R):
    if len(E) < 2 or not np.any(R > 0):
        return None
    r = V.bin_rates(E, R, V.rk_probs(E)) * V.GDAY
    k = sorted(V.SNOLAB_EXPO)
    sig = [r[n] * V.SNOLAB_EXPO[n] for n in k]
    if max(sig) <= 0:
        return None
    return float(V.combined_ul(sig, [V.SNOLAB_OBS[n][0] for n in k], [V.SNOLAB_OBS[n][1] for n in k]))


def minos(E, R):
    if len(E) < 2 or not np.any(R > 0):
        return None
    r = V.bin_rates(E, R, V.step_probs(E)) * V.GDAY
    lim = [V.SENSEI_RUL[n] / r[n] for n in (1, 2, 3, 4) if r[n] > 0]
    return float(min(lim)) if lim else None


MODELS = {f'idm_exo{d}': (lambda m, d=d, h=None: I.spectrum(V.resp, m * 1e6, -float(d), halo=h)) for d in (5, 10, 20)}
MODELS['edm'] = lambda m, h=None: core.spectrum(V.resp, m * 1e6, halo=h, extra_q_weight=lambda q: (core.Q0 / q) ** 2)

if __name__ == '__main__':
    out = dict(doc=__doc__.split('Output')[0].strip(), masses_MeV=MASSES.tolist(), snolab2023={}, minos2020_check={})
    keys = list(MODELS)                       # one shared adaptive mass grid for all models (ldm/massgrid.py)
    ms, vals = MG.refine(lambda m: [snolab(*MODELS[k](m, h=V.DAMICM_HALO)) for k in keys], MASSES, tol=0.03, max_depth=4,
                         thr_ratio=1.05)
    out['masses_MeV'] = list(ms)
    for i, k in enumerate(keys):
        out['snolab2023'][k] = [vals[m][i] for m in ms]
        print(k, ' '.join(f'{m:.3g}:{u:.2e}' for m, u in zip(ms, out['snolab2023'][k]) if u), flush=True)
    for m in (3.0, 10.0, 30.0):
        out['minos2020_check'][f'idm_exo10@{m:g}MeV'] = minos(*MODELS['idm_exo10'](m, h=V.SENSEI_HALO))
    print('MINOS check', out['minos2020_check'])
    json.dump(out, open(os.path.join(HERE, 'sensei_models.json'), 'w'), indent=1)
