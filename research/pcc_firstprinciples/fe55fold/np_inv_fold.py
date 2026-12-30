"""Dec 18 (opt-in investigation): fold np_inv curves through the Fe-55 spectrum, physics curves only (the same 'phys' block of
chi2_diag.py: chi2 with nothing free, chi2 with the 4 detector nuisances free, chi2 per energy band), plus the 10/50/90 % depths.
The beta / flex reference fits of chi2_diag.py are not repeated (they do not depend on the curves; see results/chi2_diag.json).
CURVES=curves_np_inv_decomp.npz OUT_TAG=_np_inv_decomp python np_inv_fold.py -> ../results/np_inv_fold<OUT_TAG>.json"""
import json, os, sys
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import chi2_diag as D  # noqa: E402  (module level = the fold set-up of chi2_diag.py, same environment defaults)

C = np.load(os.path.join(HERE, os.environ['CURVES']))
out = {'curves': os.environ['CURVES'], 'ndf_tail': int(D.tail.sum()), 'phys': {}}
for nm, ph in zip(C['names'], C['phi']):
    nm = str(nm); phm = np.maximum.accumulate(np.clip(ph, 0, 1))
    cce = np.interp(D.z, C['z_um'], phm, left=0, right=1)
    p0 = D.pulls(D.predict(cce))
    rr = least_squares(lambda q: D.pulls(D.predict(cce, *q)), [1.0, D.P.FANO, 0.0, 1.0],
                       bounds=([0.5, 0.0, -0.1, 0.7], [2.0, 1.0, 0.1, 1.3]))
    out['phys'][nm] = dict(chi2=float((p0 ** 2).sum()), bands=D.bands(p0), chi2_det=float((rr.fun ** 2).sum()),
                           nuis=dict(zip(['res_scale', 'fano', 'dE0_keV', 'bkg_scale'], map(float, rr.x))),
                           z10_50_90_um=[float(np.interp(q, phm, C['z_um'])) for q in (0.1, 0.5, 0.9)],
                           phi_at_um={f'{x:.2f}': float(np.interp(x, C['z_um'], phm)) for x in (0.0, 0.1, 0.25, 0.5, 1.0, 1.5)},
                           pulls=p0.tolist())
out['E_keV'] = D.EC[D.tail].tolist()
json.dump(out, open(os.path.join(TOP, 'results', f"np_inv_fold{os.environ.get('OUT_TAG', '')}.json"), 'w'), indent=1)
for nm, v in out['phys'].items():
    print(f"{nm[:52]:52s} z50 {v['z10_50_90_um'][1]:.3f}  chi2 {v['chi2']:6.1f}  det-free {v['chi2_det']:6.1f}  "
          + '  '.join(f"{b}:{x['chi2']:.0f}" for b, x in v['bands'].items()))
