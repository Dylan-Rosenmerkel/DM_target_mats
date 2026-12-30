"""Can a NON-uniform bulk doping fake kappa > 1? (2026-12-02, light first-principles check of the VSUB result kappa ~ 1.6)

Exact lateral spread with Einstein diffusion (kappa = 1) for holes drifting from depth z to the front (z = 0) in a fully depleted
layer of thickness d with doping N(z): E(z) = E_f - (e/eps) int_0^z N,  V = int_0^d E,  sigma^2(z) = (2kT/e) int_0^z dz'/E(z').
For uniform N this is exactly sigma^2 = -A ln(1 - B z), A = 2kT eps/(e^2 N), B = eN/(eps E_f). For each N(z) shape (same mean N):
fit -A ln(1 - B z) at VSUB 45.1 and 59.87 V (z in 0..669 um), then apply the VSUB-study procedure (1/B linear in V -> N_app, offset;
kappa_app = A e^2 N_app / (2 kT eps)). kappa_app != 1 means the uniform-doping analysis is biased by the shape.
    python src/analysis/kappa_nonuniform_doping.py
"""
import numpy as np
from scipy.optimize import curve_fit

E0, QE, KB = 8.8541878128e-12, 1.602176634e-19, 1.380649e-23
EPS, T, D = 11.7 * E0, 135.0, 669e-6
NM = 1.33e17                                   # mean N [m^-3] = 1.33e11 cm^-3
DV = 7.0                                       # true bias = VSUB + 7 V (VSUB-study offset); the analysis uses nominal VSUB
z = np.linspace(0, D, 4001)


def sigma2(N, V):
    Q = np.concatenate([[0], np.cumsum(0.5 * (N[1:] + N[:-1]) * np.diff(z))]) * QE / EPS      # int_0^z eN/eps
    Ef = (V + np.trapezoid(Q, z)) / D                                                        # V = int_0^d (Ef - Q)
    E = Ef - Q
    if E.min() <= 0:
        return None
    inv = 1 / E
    return 2 * KB * T / QE * np.concatenate([[0], np.cumsum(0.5 * (inv[1:] + inv[:-1]) * np.diff(z))])


def fitAB(s2):
    f = lambda zz, A, B: -A * np.log(np.clip(1 - B * zz, 1e-12, None))
    m = z > 20e-6
    p, _ = curve_fit(f, z[m] * 1e6, s2[m] * 1e12, p0=(185, 1.3e-3), maxfev=20000)
    return p


shapes = {
    'uniform': np.ones_like(z),
    'linear, front x1.5 / back x0.5': 1.5 - z / D,
    'linear, front x0.5 / back x1.5': 0.5 + z / D,
    'front-heavy exp (L = 200 um)': np.exp(-z / 200e-6),
    'back-heavy exp (L = 200 um)': np.exp(z / 200e-6),
    'step: front 100 um x3': np.where(z < 100e-6, 3.0, 1.0),
    'step: back 100 um x3': np.where(z > D - 100e-6, 3.0, 1.0),
}
print(f'{"N(z) shape (same mean N)":34s} {"A45":>6s} {"B45e3":>6s} {"A60":>6s} {"B60e3":>6s} | {"N_app":>8s} {"offset V":>8s} {"kappa_app":>9s}')
for name, s in shapes.items():
    N = NM * s / s.mean()
    r = []
    for V in (45.1, 59.87):
        s2 = sigma2(N, V + DV)
        if s2 is None:
            r = None; break
        r.append(fitAB(s2))
    if r is None:
        print(f'{name:34s} not fully depleted at 45.1 + 7 V'); continue
    (A1, B1), (A2, B2) = r
    slope = (1 / B2 - 1 / B1) / (59.87 - 45.1) * 1e-6                  # m/V
    N_app = EPS / (QE * D * slope)
    off = (1 / B1 * 1e-6 - D / 2) / slope - 45.1
    kap = 0.5 * (A1 + A2) * 1e-12 * QE ** 2 * N_app / (2 * KB * T * EPS)
    print(f'{name:34s} {A1:6.0f} {B1 * 1e3:6.3f} {A2:6.0f} {B2 * 1e3:6.3f} | {N_app * 1e-6:8.2e} {off:+8.1f} {kap:9.2f}')
