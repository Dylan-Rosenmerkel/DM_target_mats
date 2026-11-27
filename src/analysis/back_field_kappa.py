"""Can a weak field at the back explain the Fe-55 diffusion excess (kappa 1.41) while the muons stay at 1.12? 2026-11-27.

The lateral width of a hole cloud drifting from depth z0 (below the pixels) to the pixels is
    sigma^2(z0) = 2 (k/e) int_0^z0 T_e(E) dz / E(z)          (generalized Einstein relation; T_e = T without carrier heating)
so time spent in LOW field widens the cloud. The adopted operating point (bias 45.1 V over d = 669 um, uniform bulk donors 1.15e11 /cm3)
gives a linear field from 1268 V/cm at the pixels to 80 V/cm at the back: the reference model against which kappa is measured.
Fe-55 X-rays from the back are absorbed within ~29 um of the back surface (attenuation length at 5.9 keV), so Fe-55 probes the field near
the back; muons cross the whole thickness. If the true field near the back is weaker than the reference (higher bulk doping at the same
bias, a lower bias, or a thin undepleted layer), Fe-55 widens much more than the muons.
Near a zero-field point diffusion dominates: 1/E is capped at 1/E_c, E_c = sqrt(s kT/e) ~ 15 V/cm (s = field slope).
Scan: bias fixed, bulk donor density N varied -> back field E_b = V/d - (eN/eps) d/2. For E_b < 0 the back is undepleted over a width w;
a hole created there diffuses (field-free) to the depletion edge, adding about w^2 to sigma^2 for a deposit at the back (w^2/3 averaged
over a uniform start in the layer); deposits deeper than w are unaffected.
kappa (as in the diffusion model A = kappa 2kT eps/(e^2 N): a sigma^2 FACTOR) kappa_Fe55 = <sigma_true^2>/<sigma_ref^2> over the Fe-55 absorption depths (exponential, 29 um, from the back);
kappa_muon = sum sigma_true^2 / sum sigma_ref^2 over depths uniform in 5-665 um (as in hot_hole_diffusion.py).
Both with and without warm holes (Canali, mu0 = 2700, as hot_hole_diffusion.py).
RESULT (corrected 2026-11-27): kappa 1.41/1.12 needs N ~1.30-1.33e11, whose field implies b ~1.50e-3/um, 3-4 sigma above the measured
1.407 +- 0.027 (Fe-55) / 1.396 +- 0.035 (muons): the CCDs are NOT underdepleted (measured b -> V_fd 40 V at 45.1 V bias).
Output: data/benchmarks/diffusion/back_field_kappa.json
"""
import json, os
import numpy as np

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
T = 135.0; VS, BETA = 1.62e8 * T ** -0.52, 0.46 * T ** 0.17; MU0 = 2700.0
D_UM, V = 669.0, 45.1
EPS = 11.7 * 8.854e-14; Q = 1.602e-19
z = np.linspace(0, D_UM, 20000)
LATT = 29.0


def te(E):
    mu = MU0 / (1 + (MU0 * np.abs(E) / VS) ** BETA) ** (1 / BETA)
    return (MU0 / mu) ** 2


def field(N):
    """E(z) in V/cm (z in um from the pixels) for donor density N at fixed bias; returns E, undepleted width w (um)."""
    s = Q * N / EPS * 1e-4                       # V/cm per um
    Eb = V / (D_UM * 1e-4) - s * D_UM / 2
    if Eb >= 0:
        return (Eb + s * (D_UM - z)), 0.0
    # partially depleted: depletion width W with E(W) = 0, V = s W^2/2 (W in um, s W in V/cm -> V = s W^2 /2 * 1e-4)
    W = np.sqrt(2 * V / (s * 1e-4))
    return np.where(z < W, s * (W - z), 0.0), D_UM - W


def sig2(E, w, heat, z0s, N):
    """sigma^2 (in units of 2k T/e x um/(V/cm)) for each deposit depth z0. Where the field approaches zero, diffusion carries the holes:
    within x_c = sqrt(kT/(e s)) of a zero-field point (s = field slope) drift and diffusion are comparable, which acts as a minimum
    effective field E_c = s x_c = sqrt(s kT/e) (~15 V/cm here), used to cap 1/E."""
    s_ = Q * N / EPS * 1e-4
    Ec = np.sqrt(s_ * 8.617e-5 * T * 1e4)
    integ = (te(E) if heat else 1.0) / np.maximum(E, Ec)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(z))])
    out = np.interp(z0s, z, cum)
    if w > 0:
        dep_edge = D_UM - w
        tail = cum[np.searchsorted(z, dep_edge) - 1]
        kT_e = 8.617e-5 * T
        inside = z0s > dep_edge
        # field-free diffusion: sigma^2 += (depth into the layer)^2, converted to the same units (um^2 -> / (2 kT/e) * 1e-4 cm/um)
        extra = (z0s - dep_edge) ** 2 / (2 * kT_e) * 1e-4
        out = np.where(inside, tail + extra, out)
    return out


def main():
    E0, _ = field(1.15e11)
    zfe = D_UM - np.linspace(0.05, 150, 600); wfe = np.exp(-(D_UM - zfe) / LATT)
    zmu = np.linspace(5, 665, 133)
    ref_fe = np.sum(sig2(E0, 0, False, zfe, 1.15e11) * wfe); ref_mu = np.sum(sig2(E0, 0, False, zmu, 1.15e11))
    rows = []
    for N in np.concatenate([np.linspace(0.6e11, 1.35e11, 16), np.linspace(1.36e11, 1.6e11, 13)]):
        E, w = field(N)
        Eb = float(E[-1]) if w == 0 else 0.0
        r = dict(N_cm3=float(N), E_back_V_cm=Eb, undepleted_um=float(w))
        for heat in (False, True):
            k_fe = np.sqrt(np.sum(sig2(E, w, heat, zfe, N) * wfe) / ref_fe)
            k_mu = np.sqrt(np.sum(sig2(E, w, heat, zmu, N)) / ref_mu)
            r['warm' if heat else 'thermal'] = dict(sigma_ratio_fe55=float(k_fe), sigma_ratio_muon=float(k_mu),
                                                    kappa_fe55=float(k_fe ** 2), kappa_muon=float(k_mu ** 2))   # kappa = sigma^2 factor
        s_ = Q * N / EPS * 1e-4
        r['b_implied_per_um'] = float(s_ / E[0])               # curvature of sigma^2(z) = -A ln(1 - b z); 1/b = depletion depth if w > 0
        rows.append(r)
        print(f"N {N:.3g}: E_back {Eb:6.1f} V/cm, undepleted {w:5.1f} um, b {r['b_implied_per_um']:.4e} | thermal kappa Fe55 {r['thermal']['kappa_fe55']:.3f} "
              f"muon {r['thermal']['kappa_muon']:.3f} | warm Fe55 {r['warm']['kappa_fe55']:.3f} muon {r['warm']['kappa_muon']:.3f}",
              flush=True)
    o = os.path.join(R, 'data', 'benchmarks', 'diffusion'); os.makedirs(o, exist_ok=True)
    json.dump(dict(doc=__doc__.split('Output')[0].strip(), measured=dict(kappa_fe55=1.41, kappa_muon=1.12), rows=rows),
              open(os.path.join(o, 'back_field_kappa.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
