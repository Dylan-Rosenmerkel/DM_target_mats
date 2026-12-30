"""Split the factor ~2 between our DAMIC-M 2025 DM-electron recast and the published (QEdark) curves into screening and the
remaining difference between silicon calculations: recast with QCDark2 screened (Im[-1/eps], CCDarkSens) and unscreened (Im eps,
the quantity QEdark-type crystal form factors correspond to). Output: audit/screening_split.json
Run: python research/ldm_models/audit/screening_split.py"""
import json, os, sys
import numpy as np
import h5py
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
sys.argv = sys.argv[:1]
from ldm import core   # noqa: E402
from ldm.core import response_from_arrays, ALPHA, ME, HBARC_EV_A   # noqa: E402
import validation_recasts as V   # noqa: E402

with h5py.File(os.path.join(HERE, '..', 'data', 'ext', 'Si_comp.h5'), 'r') as f:
    E, q, eps = f['E'][()], f['q'][()], f['epsilon'][()]
W_un = np.clip(np.nan_to_num(eps.imag), 0, None)
scr = core.default_response()
uns = response_from_arrays(q * ALPHA * ME / HBARC_EV_A, E, W_un, scr['E_gap_eV'], 2.329, material='Si_QCDark2_unscreened',
                           response='unscreened')
out = {}
for med, lab, curve in ((np.inf, 'heavy', 'heavy_mediator/DAMIC-M_2025_QEDark_DMe_heavymediator.txt'),
                        (0.0, 'light', 'light_mediator/DAMIC-M_2025_QEDark_DMe_ulightmediator.txt')):
    ref = V.load_prev(curve)
    rows = []
    for m in (5.0, 10.0, 30.0, 100.0, 1000.0):
        r = {}
        for k, resp in (('screened', scr), ('unscreened', uns)):
            V.resp = resp
            v = V.damicm_dme(m, med)
            r[k] = float(v[0]) / V.interp_prev(ref, m) if v else None
        rows.append(dict(m_MeV=m, **r))
        print(f'{lab} m={m:g} MeV  ours/published: screened {r["screened"]:.2f}  unscreened {r["unscreened"]:.2f}', flush=True)
    out[lab] = rows
json.dump(out, open(os.path.join(HERE, 'screening_split.json'), 'w'), indent=1)
