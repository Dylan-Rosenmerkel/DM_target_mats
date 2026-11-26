"""Warm-hole transverse diffusion in the CCD drift field at 135 K: can carrier heating explain kappa = 1.41? 2026-11-26.

In a field E the holes heat up (carrier temperature T_e > T). The lateral spread of a cloud drifting over dz is
d(sigma^2) = 2 D_T dz / v_d, with the generalized Einstein relation D_T = mu(E) k T_e / e and v_d = mu(E) E:
    d(sigma^2) = 2 (k T_e / e) dz / E,
so the excess over the thermal (lattice-temperature) width is the drift-time-weighted mean of T_e/T:
    kappa(z0)^2 = int_0^z0 (T_e/T) dz/E / int_0^z0 dz/E          (z0: depth of the deposit below the pixels).
T_e(E) two ways:
  (a) MEASURED drift velocities (Canali et al. 1975 hole parametrization, valid 6-430 K):
      mu = mu0 / [1 + (mu0 E / v_s)^beta]^(1/beta), v_s = 1.62e8 T^-0.52 cm/s, beta = 0.46 T^0.17; with acoustic scattering
      mu ~ T_e^(-1/2), so T_e/T = (mu0/mu)^2;
  (b) upper bound, Shockley's acoustic-only warm-carrier result T_e/T = [1 + sqrt(1 + (3 pi/8)(mu0 E/u)^2)] / 2 (u = 9e5 cm/s; no
      optical-phonon or band-warping relaxation).
Field: uniform space charge, N = 1.15e11 /cm3, V_b = 45.1 V, d = 669 um (the adopted operating point): E from 1268 V/cm at the
pixels to 80 V/cm at the back. mu0 at 135 K = 2700 cm2/Vs (range 2000-3500).
(A direct Monte Carlo with inelastic acoustic scattering was tried first; its low-field limit violated the Einstein relation,
so the analytic route with measured velocities is used.)
Output: data/benchmarks/diffusion/hot_hole_diffusion.json
"""
import json, os
import numpy as np

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
T = 135.0
VS, BETA = 1.62e8 * T ** -0.52, 0.46 * T ** 0.17
z = np.linspace(0, 669, 6000)
Ez = 1268 - 1.776 * z
W = 1 / Ez


def te_canali(E, mu0):
    mu = mu0 / (1 + (mu0 * E / VS) ** BETA) ** (1 / BETA)
    return (mu0 / mu) ** 2


def te_shockley(E, mu0, u=9e5):
    x = mu0 * E / u
    return 0.5 * (1 + np.sqrt(1 + 3 * np.pi / 8 * x ** 2))


def kappa(Te, z0):
    m = z <= z0
    return float(np.sqrt(np.trapezoid(Te[m] * W[m], z[m]) / np.trapezoid(W[m], z[m])))


def kappa_depth_avg(Te):
    zs = np.linspace(5, 665, 133)
    wt = [np.trapezoid(W[z <= a], z[z <= a]) for a in zs]                  # sigma^2 weight of each depth (uniform in depth)
    return float(np.sqrt(np.sum([kappa(Te, a) ** 2 * w for a, w in zip(zs, wt)]) / np.sum(wt)))


def main():
    out = dict(doc=__doc__.split('Output')[0].strip(), T_K=T, v_s_cm_s=VS, beta=BETA, cases={})
    for name, f in (('canali', te_canali), ('shockley_bound', te_shockley)):
        for mu0 in (2000.0, 2700.0, 3500.0):
            Te = f(Ez, mu0)
            r = dict(Te_over_T_at={str(e): float(f(float(e), mu0)) for e in (80, 300, 700, 1268)},
                     kappa_back_665um=kappa(Te, 665.0), kappa_100um=kappa(Te, 100.0), kappa_300um=kappa(Te, 300.0),
                     kappa_depth_averaged=kappa_depth_avg(Te))
            out['cases'][f'{name}_mu0_{mu0:.0f}'] = r
            print(f"{name:15s} mu0 {mu0:5.0f}: Te/T at 80/300/1268 V/cm {r['Te_over_T_at']['80']:.3f}/{r['Te_over_T_at']['300']:.3f}/"
                  f"{r['Te_over_T_at']['1268']:.3f};  kappa back {r['kappa_back_665um']:.3f}, 100 um {r['kappa_100um']:.3f}, "
                  f"depth-avg {r['kappa_depth_averaged']:.3f}   (measured: Fe-55 back 1.41, muons 1.12)")
    o = os.path.join(R, 'data', 'benchmarks', 'diffusion'); os.makedirs(o, exist_ok=True)
    json.dump(out, open(os.path.join(o, 'hot_hole_diffusion.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
