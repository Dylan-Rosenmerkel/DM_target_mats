"""Self-repulsion of a muon track's charge (a LINE charge) and the muon diffusion amplitude (the kappa puzzle). 2026-11-27.

For a line of linear charge density lambda (holes/um) the radial self-field E = lambda e / (2 pi eps r) gives, exactly in mean field for any
radial profile (2D virial), d<r^2>/dt = 4 D + mu lambda e / (2 pi eps), i.e. per lateral direction d sigma^2/dt = 2 D + mu lambda e/(4 pi eps):
unlike a point cloud (excess ~ a/sigma, fading as it grows) the line excess does not fade with the width. The field gradient stretches the
track along z (lambda(t) = lambda0 exp(-gamma t), gamma = mu e N/eps; exp(-gamma t_drift) = 1 - b z0), so for a segment from depth z0
    sigma^2 = A_th [-ln(1 - b z0)] + (e lambda0 / (4 pi eps E0)) z0,        A_th = 2 kT/(e b E0) = 131 um^2.
Muons in Si: ~75 e-h/um most probable (MIP), up to ~150 in the Landau tail. We emulate a fit of sigma^2(z) = A (-ln(1 - b z)) with free A, b
over 5-665 um (as for the measured muon fits) and the extrapolation of A to zero density, and compare with the measured muon numbers
(raw A = 186 +- 16, b = 1.396e-3; corrected to zero density A ~ 162, b ~ 1.33e-3).
Output: data/benchmarks/diffusion/muon_line_repulsion.json
"""
import json, os
import numpy as np
from scipy.optimize import curve_fit
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
KT = 8.617333e-5 * 135.0; COUL = 1.229e-4; ENE = 1.776e-4; B = 1.40e-3; E0 = ENE / B; ATH = 2 * KT / (B * E0)
z = np.linspace(5, 665, 133)
f = lambda zz, A, b: A * -np.log(1 - b * zz)
out = dict(doc=__doc__.split('Output')[0].strip(), A_th=ATH, rows=[])
for lam in (0, 25, 50, 75, 100, 150):
    s2 = ATH * -np.log(1 - B * z) + COUL * lam * z / E0
    (A, b), _ = curve_fit(f, z, s2, p0=(ATH, B))
    k_seg = s2 / (ATH * -np.log(1 - B * z))
    out['rows'].append(dict(lambda_per_um=lam, fit_A=float(A), fit_b=float(b), kappa_fit=float(A / ATH), excess_at_100um=float(k_seg[np.argmin(abs(z - 100))]),
                            excess_at_650um=float(k_seg[np.argmin(abs(z - 650))])))
    print(f'lambda {lam:4d}/um: fit A {A:6.1f} (kappa {A/ATH:.3f}), b {b*1e3:.3f}e-3; segment excess at 100/650 um: {k_seg[np.argmin(abs(z-100))]:.3f}/{k_seg[-1]:.3f}')
lam = np.array([r['lambda_per_um'] for r in out['rows']]); Af = np.array([r['fit_A'] for r in out['rows']])
p = np.polyfit(lam, Af, 1); out['linear_dA_dlambda'] = float(p[0]); out['A_extrapolated_to_0'] = float(p[1])
print(f'A rises {p[0]:.2f} um^2 per e/um; extrapolation to zero density recovers A = {p[1]:.1f} (true {ATH:.1f})')
json.dump(out, open(os.path.join(R, 'data', 'benchmarks', 'diffusion', 'muon_line_repulsion.json'), 'w'), indent=1)
