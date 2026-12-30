"""Limits on magnetic-dipole and anapole DM (and the generic spin operators O4, O6, O9) from the published DAMIC-M 2025 data and
SENSEI@SNOLAB 2023 data, same machinery as damicm2025_models.py / sensei_models.py; rates from ldm/eft.py (density response exact for
the spin operators; electron-velocity part: 'qedark' (headline, QEdark-EFT correction factor), bracketed by 'qedark_lo' / 'qedark_hi'; 'dm' = DM-velocity only, the pre-2026-12-10 treatment).
Limits are on the model coupling: magnetic dipole g/Lambda [1/eV] -> mu_chi/mu_B; anapole g/Lambda^2 [1/eV^2] -> GeV^-2.
Output: audit/eft_models.json.  Run: python research/ldm_models/audit/eft_models.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
_ARGS, sys.argv = sys.argv[1:], sys.argv[:1]
from ldm import eft   # noqa: E402
import validation_recasts as V   # noqa: E402
import sensei_models as S   # noqa: E402
import jsonio   # noqa: E402
from ldm import massgrid as MG   # noqa: E402

MASSES = np.geomspace(0.5, 1000.0, 19)
G_REF = dict(magnetic_dipole=1e-12, anapole=1e-20)     # reference couplings; rate ~ G^2


def damicm(E, R):
    if len(E) < 2 or not np.any(R > 0):
        return None
    r = V.damicm_limit(V.bin_rates(E, R, V.rk_probs(E)))
    return None if r is None else float(r[0])


MODES = ('dm', 'qedark_lo', 'qedark', 'qedark_hi')
EXPS = (('damicm2025', damicm), ('snolab2023', S.snolab))

if __name__ == '__main__':
    # Adaptive mass grid per model (ldm/massgrid.py), shared by its modes and experiments.
    # Usage: python eft_models.py [magnetic_dipole,anapole]   (parallel jobs fill the same json under a lock; masses per model in
    # masses_by_model, masses_MeV kept for the magnetic dipole's grid only if it is the sole model)
    f = os.path.join(HERE, 'eft_models.json')
    for model in (_ARGS[0].split(',') if _ARGS else list(G_REF)):
        G = G_REF[model]

        def lims(m, model=model, G=G):
            v = []
            for mode in MODES:
                E, R = eft.spectrum(V.resp, m * 1e6, model, G, halo=V.DAMICM_HALO, vperp_mode=mode)
                for _, fn in EXPS:
                    u = fn(E, R)                       # limit on the rate scale -> coupling limit G sqrt(u)
                    v.append(None if u is None else float(G * np.sqrt(u)))
            return v
        ms, vals = MG.refine(lims, MASSES, tol=0.03, max_depth=4, thr_ratio=1.05)
        rows = {}
        i = 0
        for mode in MODES:
            for exp, _ in EXPS:
                ul = [vals[m][i] for m in ms]
                i += 1
                key = f'{model}|{mode}|{exp}'
                rows[key] = dict(mchi_MeV=list(ms), coupling=ul,
                                 physical=[None if g is None else eft.coupling_to_physical(model, g) for g in ul],
                                 sigma_bar=[None if g is None else eft.sigma_bar(model, m * 1e6, g) for g, m in zip(ul, ms)])
                print(key, len(ms), 'masses;', ' '.join(f'{m:.3g}:{p:.2e}' for m, p in zip(ms, rows[key]['physical']) if p), flush=True)

        def put(d, rows=rows):
            d.setdefault('doc', __doc__.split('Output')[0].strip())
            d['G_ref'] = G_REF
            d.setdefault('limits', {}).update(rows)
        jsonio.update(f, put)
