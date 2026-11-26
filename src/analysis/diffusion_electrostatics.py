"""Diffusion model checks against the user's round-2 measurements (2026-11-26; docs/theory/user_pcc_diffusion_round2_2026-11-18.md).

Uniform-doping, fully depleted layer:  sigma^2(z) = -A ln(1 - b z),  A = kappa 2 k T eps / (e^2 N),  b = e N / (eps E0),
E0 = V_b/d + e N d / (2 eps),  i.e.  1/b = eps V_b / (e N d) + d/2.
Measured (45.1 V, 135 K): A = 185 um^2, b = 1.40e-3 /um, d = 669 um; muons corrected for repulsion A 162, b 1.33e-3.
Warm/cold (185 / 135 K): back-side K-alpha sigma_x ratio 1.250 +- 0.006 (24 CCDs); Einstein at fixed field 1.171; muon b rises 3-8 %.
Checks:
 (1) kappa = 1 (pure thermal diffusion): N from A, then V_b from b -> compare with VSUB = 45.1 V (user: 27.0 +- 0.5 V);
 (2) temperature: how much must the space charge (hence b) rise between 135 and 185 K, at fixed V_b, to give 1.250? The layer is near
     full depletion (1 - b d ~ 0.06), so sigma at the back is very sensitive to b. Compare with the muon 3-8 %.
 (3) the same with V_b free: the T dependence of a bias offset V_b = VSUB - V_off.
Output: data/benchmarks/diffusion_electrostatics.json
"""
import json, os
import numpy as np
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
e, kB, eps = 1.602176634e-19, 1.380649e-23, 11.7 * 8.8541878128e-12          # SI
d = 669e-6; VSUB = 45.1; zK = d - 28e-6                                     # Fe-55 back K-alpha events: mean depth ~28 um from the back
T1, T2 = 135.0, 185.0


def N_from_b(b, Vb):                     # 1/b = eps Vb / (e N d) + d/2
    return eps * Vb / (e * d * (1 / b - d / 2))


def A_thermal(T, N, kappa=1.0):
    return kappa * 2 * kB * T * eps / (e ** 2 * N)


def sig2(A, b, z):
    return -A * np.log(1 - b * z)


out = {}
# (1) kappa = 1
for lab, A_um2, b_um in (('Fe-55 round 2', 185.0, 1.40e-3), ('muons, repulsion-corrected', 162.0, 1.33e-3)):
    A, b = A_um2 * 1e-12, b_um * 1e6
    N = 2 * kB * T1 * eps / (e ** 2 * A)                                       # kappa = 1
    E0 = e * N / (eps * b); Vb = d * (E0 - e * N * d / (2 * eps))
    Nv = N_from_b(b, VSUB); kap = A / A_thermal(T1, Nv)
    out[lab] = dict(kappa1_N_cm3=N * 1e-6, kappa1_Vb_V=Vb, Vb_offset_V=VSUB - Vb, at_VSUB_N_cm3=Nv * 1e-6, at_VSUB_kappa=kap,
                    Vfd_at_VSUB_V=e * Nv * d * d / (2 * eps), one_minus_bd=1 - b * d)
    print(f'{lab:28s}: kappa=1 -> N {N*1e-6:.3g} cm^-3, V_b {Vb:.1f} V (offset {VSUB-Vb:.1f} V from VSUB); '
          f'at V_b = VSUB: N {Nv*1e-6:.3g}, kappa {kap:.2f}, V_fd {e*Nv*d*d/(2*eps):.1f} V, 1-bd {1-b*d:.3f}')

# (2) temperature at fixed V_b = VSUB: required rise of b (space charge) for the measured 1.250
A1, b1 = 185e-12, 1.40e3                                                   # SI: m^2, 1/m
N1 = N_from_b(b1, VSUB); kap = A1 / A_thermal(T1, N1)
s1 = sig2(A1, b1, zK)


def ratio(x, Vb=VSUB):
    b2 = b1 * (1 + x)
    if b2 * zK >= 1:
        return np.inf
    N2 = N_from_b(b2, Vb) * (N_from_b(b1, VSUB) / N_from_b(b1, Vb))         # same relative change of N at the given V_b
    A2 = A_thermal(T2, N2, kap)
    return np.sqrt(sig2(A2, b2, zK) / s1)


r0 = ratio(0.0)
x_req = brentq(lambda x: ratio(x) - 1.250, -0.2, (1 / zK) / b1 - 1 - 1e-6)
out['temperature'] = dict(einstein_fixed_field=float(np.sqrt(T2 / T1)), model_b_unchanged=float(r0), required_b_rise=float(x_req),
                          ratio_for_b_rise={f'{x:.2f}': float(ratio(x)) for x in (0.0, 0.01, 0.02, 0.03, 0.05, 0.08)},
                          measured=1.250, muon_b_rise='0.03-0.08')
print(f'warm/cold back sigma ratio: Einstein (fixed field) {np.sqrt(T2/T1):.3f}; model with b unchanged {r0:.3f}; '
      f'b rise needed for 1.250: {100*x_req:.1f} % (muons: 3-8 %)')
for x in (0.01, 0.02, 0.03, 0.05, 0.08):
    print(f'   b +{100*x:.0f} %: ratio {ratio(x):.3f}')
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'diffusion_electrostatics.json'), 'w'), indent=1)
