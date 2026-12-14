"""Fe-55 photoelectron + Auger smearing of the measured partial-charge-collection (PCC) profile. 2026-11-27 (directions item 4).

The back-window fit of the Fe-55 spectrum gives the collection probability eta(z') at the X-ray absorption depth, assuming the 5.9 keV is
deposited at a point. It is not: Si K-shell photoabsorption makes a 4.06 keV photoelectron (dipole angular distribution, ~sin^2 theta
about the photon direction, which is +z' for X-rays entering from the back) and, after the K vacancy decays (fluorescence yield 4.7 %,
neglected), a 1.62 keV KLL Auger electron (isotropic) plus ~0.2 keV of L-shell cascade deposited on the spot. Electrons ranges are a few
tenths of a micron, comparable to the onset scale. What the fit measures is therefore the SMEARED profile
    f(z0) = < sum_i e_i eta(z_i) > / 5.9 keV
over the deposits (z_i, e_i) of an absorption at z0 (z' below the poly/Si interface; deposits at z' < 0, in the D_STACK_UM = 1.45 um
dead stack of oxides + poly, are lost; until 2026-12-14 the stack was taken as 3.3 um).
Steps:
  1. deposit kernels from the Joy single-scattering MC (dmtargets.electron_mc) on a grid of absorption depths;
  2. point vs smeared crossings (10/50/90 %) and onset for each candidate profile (Gumbel fit, H4 135 K, the three P-diffusion profiles);
  3. refit of the predicted P profiles (p_diffusion_profile.py) to the Fe-55 crossings with the SMEARED model. The crossings,
     1.7/3.1/4.0 um from the OUTER surface, are FE55_SI_UM = 0.25/1.65/2.55 um in z' (applied at z' itself until 2026-12-14).
Output: data/pcc/fe55_smearing.json (+ the refitted profiles in data/pcc/cce_pdiff_smear.json, PROFILE_SET 'pdiffs').
"""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
sys.path.insert(0, os.path.join(R, 'src', 'analysis'))
from dmtargets.electron_mc import track                      # noqa: E402
from dmtargets.cce_models import D_STACK_UM, FE55_SI_UM, cce, crossings, N_BULK, s_ohmic      # noqa: E402
from dmtargets.pcc_background import gumbel_profile          # noqa: E402
import p_diffusion_profile as pdp                            # noqa: E402

rng = np.random.default_rng(55)
E_PE, E_AUG, E_LOC = 4.06, 1.62, 5.9 - 4.06 - 1.62
T_DEAD = D_STACK_UM
NEV = int(os.environ.get('NEV', 400))
Z0 = np.linspace(0.0, 8.0, 81)
TGT = np.array(FE55_SI_UM)
zc = np.linspace(0, 8, 1601)


def mu_dipole(n):
    """cos(theta) w.r.t. +z' for p(mu) ~ 1 - mu^2 (rejection sampling)."""
    out = []
    while len(out) < n:
        m = rng.uniform(-1, 1, 4 * n); keep = rng.random(4 * n) < 1 - m ** 2
        out.extend(m[keep].tolist())
    return np.array(out[:n])


def kernels():
    """For each absorption depth: list of (z array, e array) per event, energies in keV."""
    K = []
    for z0 in Z0:
        evs = []
        for mu in mu_dipole(NEV):
            zp, ep, _ = track(E_PE, z0, mu, rng, t_dead=T_DEAD)
            za, ea, _ = track(E_AUG, z0, rng.uniform(-1, 1), rng, t_dead=T_DEAD)
            evs.append((np.concatenate([zp, za, [z0]]), np.concatenate([ep * 1e-3, ea * 1e-3, [E_LOC]])))       # track() returns eV
        K.append(evs)
    return K


def smeared(K, eta):
    """f(z0) and its per-event spread for a profile eta(z) (callable, eta = 0 for z < 0)."""
    f = np.zeros(len(Z0)); s = np.zeros(len(Z0))
    for j, evs in enumerate(K):
        q = np.array([np.sum(e * np.where(z < 0, 0.0, eta(np.maximum(z, 0)))) / 5.9 for z, e in evs])
        f[j], s[j] = q.mean(), q.std()
    return f, s


def onset(zz, phi):
    return {f'eta_{z:g}um': float(np.interp(z, zz, phi)) for z in (0.0, 0.25, 0.5, 1.0)}


def main():
    K = kernels()
    rg = [np.sqrt(np.sum(e * (z - Z0[j]) ** 2) / np.sum(e)) for j in range(len(Z0)) for z, e in K[j][:50]]
    print(f'kernel: energy-weighted rms spread of the deposit {np.mean(rg):.3f} um (median {np.median(rg):.3f})', flush=True)
    g = gumbel_profile(*FE55_SI_UM)
    prof = {'gumbel_fit': lambda z: 1 - np.exp(-np.exp((z - g['mu']) / g['beta']))}
    h4 = json.load(open(os.path.join(R, 'data', 'pcc', 'cce_h4_manybody.json')))
    prof['H4_135K'] = (lambda z, _z=np.array(h4['z_um']), _p=np.array(h4['cce']['H4_135K']): np.interp(z, _z, _p, right=1.0))
    pd = json.load(open(os.path.join(R, 'data', 'pcc', 'cce_pdiff.json')))
    for m, p in pd['cce'].items():
        prof[m] = (lambda z, _z=np.array(pd['z_um']), _p=np.array(p): np.interp(z, _z, _p, right=1.0))
    out = dict(doc=__doc__.split('Output')[0].strip(), z0_um=Z0.tolist(), nev=NEV, profiles={})
    for m, eta in prof.items():
        f, s = smeared(K, eta)
        pt = eta(Z0)
        cp, cs = crossings(Z0, pt), crossings(Z0, f)
        out['profiles'][m] = dict(point=pt.tolist(), smeared=f.tolist(), smeared_event_rms=s.tolist(), crossings_point=cp,
                                  crossings_smeared=cs, onset_point=onset(Z0, pt), onset_smeared=onset(Z0, f))
        print(f"{m:24s} crossings point {np.round(cp, 2)} -> smeared {np.round(cs, 2)}; eta(0) {pt[0]:.3g} -> {f[0]:.3g}, "
              f"eta(0.5) {np.interp(0.5, Z0, pt):.3g} -> {np.interp(0.5, Z0, f):.3g}", flush=True)
    # refit the P-diffusion profiles so that the SMEARED collection reproduces the Fe-55 crossings
    refit = {}
    for model, T_C, t0 in (('fair_tsai', 950, 228), ('fair_tsai', 1050, 43), ('fair', 1100, 229)):
        best = None
        for t in np.geomspace(t0 / 2.5, t0 * 2.5, 15):
            C = pdp.diffuse(T_C, float(t), 3e20, model)
            tab = (pdp.zg[C > 2 * N_BULK], C[C > 2 * N_BULK])
            phi = cce('H4', zc, S_cm_s=s_ohmic(135.0), table=tab)
            eta = (lambda z, _p=phi: np.interp(z, zc, _p, right=1.0))
            f, _ = smeared(K, eta)
            cr = np.array(crossings(Z0, f))
            rms = float(np.sqrt(np.mean((cr - TGT) ** 2))) if np.all(np.isfinite(cr)) else np.inf
            if best is None or rms < best[0]:
                best = (rms, float(t), phi, f, cr)
        rms, t, phi, f, cr = best
        lab = f'{model}_{T_C}C_{t:.0f}min_smear'
        refit[lab] = dict(t_min=t, rms_um=rms, crossings_smeared=cr.tolist(), crossings_true=crossings(zc, phi),
                          onset_true=onset(zc, phi), cce=phi.tolist())
        print(f'refit {lab}: smeared crossings {np.round(cr, 2)} (rms {rms:.2f}); true-profile crossings '
              f'{np.round(crossings(zc, phi), 2)}; eta(0) {phi[0]:.3g}', flush=True)
    out['refit'] = {k: {kk: vv for kk, vv in v.items() if kk != 'cce'} for k, v in refit.items()}
    json.dump(out, open(os.path.join(R, 'data', 'pcc', 'fe55_smearing.json'), 'w'), indent=1)
    json.dump(dict(doc='P-diffusion profiles refitted with the Fe-55 photoelectron/Auger smearing (fe55_smearing.py); H4, 135 K, '
                       'S = s_ohmic(135 K) (ohmic poly)', z_um=zc.tolist(), cce={k: v['cce'] for k, v in refit.items()}),
              open(os.path.join(R, 'data', 'pcc', 'cce_pdiff_smear.json'), 'w'))


if __name__ == '__main__':
    main()
