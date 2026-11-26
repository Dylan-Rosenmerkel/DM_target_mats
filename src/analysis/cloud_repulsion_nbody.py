"""First-principles test: can Coulomb self-repulsion of the hole cloud explain the extra Fe-55 spread (kappa = 1.41) while keeping the
measured charge dependence over 6-60 keV to "at most a few %"? (2026-11-26)

N-body drift-diffusion of one charge cloud in the depleted CCD, in the cloud's centroid frame:
  * diffusion: Brownian kicks with D = mu kT/e (Einstein), T = 135 K;
  * the CCD field E(z) = E0 (1 - b z) (measured b = 1.40e-3 /um, V = 45.1 V): it stretches the cloud along z at the rate
    gamma = mu e N / eps (the leading holes sit in a stronger field), which dilutes the cloud;
  * mutual Coulomb repulsion in silicon (eps = 11.7), macro-particles carrying Q / M each (mean-field exact for the variance),
    softening 0.05 um; velocity saturation v = mu E / (1 + mu E / v_sat);
  * no image charges from the gates (conservative: images would reduce the lateral push near the pixels only at the very end).
Drift time from depth z0 (um from the pixels): t = -ln(1 - b z0) / (mu E0 b), so sigma_th^2 = 2 D t = A_th (-ln(1 - b z0)), A_th = 131 um^2.
Output: data/benchmarks/diffusion/cloud_repulsion_nbody.json, kappa_eff = sigma_xy^2 / sigma_xy,th^2 per (charge, depth).
Analytic check (isotropic Gaussian, virial): d sigma^2/dt = 2D (1 + a / sigma), a = N e^2 / (24 pi^1.5 eps kT) = 1.6 um for 1600 holes.
"""
import json, os, sys, time
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
rng = np.random.default_rng(1600)
KT = 8.617333e-5 * 135.0                 # V
MU = 250.0                                # um^2 / (V ns)  (Arora, holes, 135 K, low doping: ~2500 cm^2/Vs)
D = MU * KT                               # um^2 / ns
VSAT = 100.0                              # um / ns
COUL = 1.229e-4                           # e / (4 pi eps_Si) in V um
ENE = 1.776e-4                            # e N / eps in V / um^2  (N = 1.15e11 cm^-3)
B = 1.40e-3; E0 = ENE / B                 # E0 = 0.127 V/um
GAMMA = MU * ENE                          # z-stretch rate, 1/ns
M = int(os.environ.get('NMACRO', 1500)); SOFT2 = 0.05 ** 2


def drift_cloud(nq, z0, sigma0=0.2, repulsion=True):
    t_tot = -np.log(1 - B * z0) / (MU * E0 * B)
    x = rng.normal(0, sigma0, (M, 3))
    q = nq / M
    t = 0.0
    while t < t_tot:
        if repulsion and nq > 0:
            d = x[:, None, :] - x[None, :, :]
            r2 = (d ** 2).sum(-1) + SOFT2
            E = COUL * q * (d / r2[..., None] ** 1.5).sum(1)            # V/um at each macro-particle
            v = MU * E; vm = np.linalg.norm(v, axis=1, keepdims=True); v = v / (1 + vm / VSAT)
            vmax = float(vm.max()); sig = float(np.sqrt(x[:, :2].var(0).mean()))
            dt = min(0.05, t_tot - t, 0.02 * max(sig, 0.05) / max(vmax / (1 + vmax / VSAT), 1e-9))
        else:
            v = 0.0; dt = min(0.05, t_tot - t)
        x = x + v * dt + rng.normal(0, np.sqrt(2 * D * dt), x.shape)
        x[:, 2] *= np.exp(GAMMA * dt)                                    # stretch along z by the field gradient
        t += dt
    return float(x[:, 0].var() + x[:, 1].var()) / 2, float(x[:, 2].var()), t_tot


out = dict(params=dict(T_K=135.0, mu_um2_per_Vns=MU, D_um2_per_ns=D, b_per_um=B, E0_V_per_um=E0, gamma_per_ns=GAMMA, n_macro=M), runs=[])
f = os.path.join(R, 'data', 'benchmarks', 'diffusion', 'cloud_repulsion_nbody.json'); os.makedirs(os.path.dirname(f), exist_ok=True)
for z0 in (650.0, 335.0):
    s_th = 131.0 * -np.log(1 - B * z0) + 0.2 ** 2
    for nq in (0, 400, 1600, 6400, 16000):
        t0 = time.time()
        sxy, sz, tt = drift_cloud(nq, z0, repulsion=nq > 0)
        a = nq * COUL / (6 * np.sqrt(np.pi) * KT)                         # = N e^2 / (24 pi^1.5 eps kT) in um
        out['runs'].append(dict(z0_um=z0, n_holes=nq, sigma_xy2_um2=sxy, sigma_z2_um2=sz, sigma_th2_um2=s_th, kappa_eff=sxy / s_th,
                                drift_ns=tt, a_virial_um=a))
        print(f'z0 {z0:5.0f} um  N {nq:6d}: sigma_xy^2 {sxy:7.1f} um^2 (thermal {s_th:6.1f}) kappa_eff {sxy/s_th:.3f}; sigma_z {np.sqrt(sz):5.1f} um; '
              f'{time.time()-t0:.0f} s', flush=True)
        json.dump(out, open(f, 'w'), indent=1)
