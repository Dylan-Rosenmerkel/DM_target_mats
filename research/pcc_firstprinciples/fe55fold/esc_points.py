"""How the escape peak moves the measured points: invert (data - background) as now, and (data - escape-corrected background
- predicted back-side escape events), the escape part taken from the physics model (escape.py) with the default curve.
    python esc_points.py -> results/esc_points.json"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import chi2_diag as D  # noqa: E402
import vet_points as V  # noqa: E402
import escape as E  # noqa: E402
C = np.load(os.path.join(HERE, os.environ.get('CURVES', 'curves_default.npz')))
cce = np.interp(D.z, C['z_um'], np.maximum.accumulate(np.clip(C['phi'][0], 0, 1)), left=0, right=1)
B, BKG0 = D.B.copy(), D.BKG.copy()
Mp = D.M_back(cce)
E.setup(D); esc_f, frac = E.front_escape(D)
Me = E.M_back(D, cce)
BKG1 = BKG0 - esc_f
s = (B[D.pk].sum() - BKG1[D.pk].sum()) / (D.Nf * Me[D.pk].sum())
back_esc = s * D.Nf * (Me - Mp)                       # events moved by fluorescence (escape + partial reabsorption) vs no fluorescence
z0, p0 = V.invert(B - BKG0); z1, p1 = V.invert(B - BKG1 - back_esc)
q0, q1 = V.q3(z0, p0), V.q3(z1, p1)
nb = (B - BKG1)[D.tail].sum()
out = dict(points_now=q0, points_escape_corrected=q1, shift=[b - a for a, b in zip(q0, q1)],
           back_escape_counts=float(-np.minimum(back_esc, 0)[D.pk].sum()), front_escape_fraction_fit=frac,
           back_escape_into_tail=float(np.maximum(back_esc, 0)[D.tail].sum()), tail_counts=float(nb))
json.dump(out, open(os.path.join(HERE, 'results', 'esc_points.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
