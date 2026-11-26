"""Near-gap light as a source of isolated single-electron events in a Skipper-CCD at 135 K. 2026-11-26.

A charged particle or a recombining carrier can emit photons with energies near the Si band gap. Such a photon is absorbed only
weakly at 135 K: absorption lengths of mm to cm at 1.10-1.25 eV. It can therefore travel far from the track, trapped in the CCD by
total internal reflection (n = 3.5: escape cone 16.6 deg), before it makes ONE electron-hole pair somewhere else: an isolated 1e-
event, indistinguishable from a dark-matter single electron (Du, Egana-Ugrinovic, Essig, Sholapurkar, PRX 12, 011009 (2022)).
Here, at the JHU/DAMIC-M operating point:
  * absorption alpha(E, T): Rajkanan, Singh & Shewchun, Solid-State Electron. 22, 793 (1979), the standard phonon-assisted
    indirect-gap model valid 20-500 K (two phonons 18.3 / 57.7 meV, two indirect gaps, direct gap 3.2 eV, Eg(T) built in);
  * refractive index n = sqrt(eps_inf) = 3.42 from our DFT dielectric function (data/dmchain/Si), used for Cherenkov and the
    escape cone;
  * sources (photons per event, energy-resolved):
      - Cherenkov: d2N/dx dE = (alpha_fs / hbar c) (1 - 1/(beta^2 n^2)) = 370 (1 - 1/(beta n)^2) /(eV cm), above beta = 1/n
        (electrons above 23 keV), along the CSDA path (relativistic Bethe stopping) of: a vertical cosmic muon; a 210Bi beta
        electron from the back surface (allowed spectrum shape, Q = 1.162 MeV, inward half); 210Pb electrons (<= 63.5 keV);
      - recombination luminescence of the holes lost in the n+ back layer (the PCC loss): radiative fraction
        B n / (B n + C n^2) at n = 3e20 (B(135 K) = 2-8e-14 cm^3/s, Auger C = 2.8e-31 cm^6/s); spectrum at the narrowed,
        Fermi-filled gap of the n+ layer (many-body BGN 178 meV, Burstein-Moss filling ~0.09 eV, phonon replica -58 meV);
  * photon transport: Monte Carlo in a slab of thickness 669 um and lateral size 9.2 x 2.3 cm (DAMIC-M CCD). Bulk absorption
    alpha(E); each surface hit inside the escape cone escapes, outside it reflects with an absorption loss per bounce f_back
    (free carriers in the n+ back layer, AR stack) or f_front (gates, channel stops, metal); photons reaching an edge are lost.
    A photon absorbed more than 45 um (3 pixels) laterally from its emission point is an ISOLATED single electron.
Output: data/benchmarks/subgap_light.json
"""
import json, os
import numpy as np

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
KB = 8.617333e-5
T = 135.0
N_IDX = 3.42
D_UM, LX_UM, LY_UM = 669.0, 92000.0, 23000.0
ISO_UM = 45.0
EGRID = np.linspace(1.00, 1.60, 121)                 # photon energies (eV)


def alpha_rss(E, T=T):
    """Si absorption coefficient (1/cm), Rajkanan-Singh-Shewchun 1979."""
    beta, gam = 7.021e-4, 1108.0
    Eg0 = (1.1557, 2.5); Egd0 = 3.2
    Ep = (1.827e-2, 5.773e-2); C = (5.5, 4.0); A = (3.231e2, 7.237e3); Ad = 1.052e6
    sh = beta * T * T / (T + gam)
    a = np.zeros_like(np.asarray(E, float))
    for i in range(2):
        for j in range(2):
            Eg = Eg0[j] - sh
            x1 = np.clip(E - Eg + Ep[i], 0, None); x2 = np.clip(E - Eg - Ep[i], 0, None)
            a = a + C[i] * A[j] * (x1 ** 2 / np.expm1(Ep[i] / (KB * T)) + x2 ** 2 / (1 - np.exp(-Ep[i] / (KB * T))))
    a = a + Ad * np.sqrt(np.clip(E - (Egd0 - sh), 0, None))
    return a


def bethe_e(Tk):
    """Electron collision stopping power in Si (MeV/cm), relativistic Bethe (Rohrlich-Carlson), Tk kinetic in MeV."""
    me = 0.511; tau = Tk / me; g = tau + 1; b2 = 1 - 1 / g ** 2; I = 173e-6 / me
    F = 1 - b2 + (tau ** 2 / 8 - (2 * tau + 1) * np.log(2)) / (tau + 1) ** 2
    return 0.1535 * (14 / 28.086) / b2 * (np.log(tau ** 2 * (tau + 2) / (2 * I ** 2)) + F) * 2.329


def cherenkov_path_weight(T0_MeV, n=N_IDX, path_cap_cm=None):
    """int (1 - 1/(beta n)^2) ds over the slowing-down from T0 to threshold (cm), optionally capped (track leaves the CCD)."""
    Tth = 0.511 * (1 / np.sqrt(1 - 1 / n ** 2) - 1)
    if T0_MeV <= Tth:
        return 0.0
    Ts = np.linspace(Tth, T0_MeV, 400)
    g = Ts / 0.511 + 1; b2 = 1 - 1 / g ** 2
    w = np.clip(1 - 1 / (b2 * n * n), 0, None)
    ds = 1 / bethe_e(Ts)                                                       # cm per MeV
    s = np.concatenate([[0], np.cumsum(0.5 * (ds[1:] + ds[:-1]) * np.diff(Ts))])[::-1]   # path from T0 down to each T
    s = s[0] - s                                                               # distance travelled when at Ts (from T0)
    s = s[::-1] if False else s
    integrand = w * ds
    if path_cap_cm is None:
        return float(np.trapezoid(integrand, Ts))
    trav = np.concatenate([[0], np.cumsum(0.5 * (ds[::-1][1:] + ds[::-1][:-1]) * -np.diff(Ts[::-1]))])   # from T0 downward
    keep = trav <= path_cap_cm
    Tk = Ts[::-1][keep]
    return float(np.trapezoid((w * ds)[::-1][keep], -Tk)) if keep.sum() > 1 else 0.0


def bi210_spectrum(n=300):
    Q = 1.1615; me = 0.511
    Tk = np.linspace(1e-3, Q - 1e-3, n); W = Tk + me; p = np.sqrt(W ** 2 - me ** 2)
    f = p * W * (Q - Tk) ** 2
    return Tk, f / np.trapezoid(f, Tk)


def transport(E, n_ph, z0_um, f_back, f_front, rng):
    """Fraction of photons of energy E absorbed in the bulk, and the fraction absorbed >ISO_UM laterally from the emission point."""
    a = alpha_rss(np.array([E]))[0] * 1e-4                                     # 1/um
    if a <= 0:
        return 0.0, 0.0
    ct = rng.uniform(-1, 1, n_ph); ph = rng.uniform(0, 2 * np.pi, n_ph); st = np.sqrt(1 - ct ** 2)
    x = rng.uniform(0, LX_UM, n_ph); y = rng.uniform(0, LY_UM, n_ph)
    x0, y0 = x.copy(), y.copy(); z = np.full(n_ph, z0_um, float) if np.ndim(z0_um) == 0 else np.asarray(z0_um, float).copy()
    ux, uy, uz = st * np.cos(ph), st * np.sin(ph), ct
    cos_c = np.sqrt(1 - 1 / N_IDX ** 2)
    alive = np.ones(n_ph, bool); absb = np.zeros(n_ph, bool); iso = np.zeros(n_ph, bool)
    for _ in range(4000):
        if not alive.any():
            break
        i = np.nonzero(alive)[0]
        s_abs = -np.log(rng.random(len(i))) / a
        s_wall = np.where(uz[i] > 0, (D_UM - z[i]) / np.maximum(uz[i], 1e-12), z[i] / np.maximum(-uz[i], 1e-12))
        s = np.minimum(s_abs, s_wall)
        xn, yn = x[i] + ux[i] * s, y[i] + uy[i] * s
        out = (xn < 0) | (xn > LX_UM) | (yn < 0) | (yn > LY_UM)
        alive[i[out]] = False
        ok = ~out
        ii = i[ok]; x[ii], y[ii] = xn[ok], yn[ok]; z[ii] = z[ii] + uz[ii] * s[ok]
        hit_abs = s_abs[ok] < s_wall[ok]
        ia = ii[hit_abs]
        absb[ia] = True; alive[ia] = False
        iso[ia] = np.hypot(x[ia] - x0[ia], y[ia] - y0[ia]) > ISO_UM
        iw = ii[~hit_abs]
        if len(iw):
            back = uz[iw] < 0                                          # z = 0 is the back surface, z = D the front (pixels)
            esc = np.abs(uz[iw]) > cos_c                               # inside the escape cone
            lossp = np.where(back, f_back, f_front)
            lost = esc | (rng.random(len(iw)) < lossp)
            alive[iw[lost]] = False
            uz[iw[~lost]] *= -1
            z[iw] = np.clip(z[iw], 1e-6, D_UM - 1e-6)
    return float(absb.mean()), float(iso.mean())


def main():
    rng = np.random.default_rng(3)
    out = dict(doc=__doc__.split('Output')[0].strip(), T_K=T, n=N_IDX, E_eV=EGRID.tolist(), alpha_cm=alpha_rss(EGRID).tolist())
    print('alpha(1.10/1.15/1.20/1.30/1.50 eV) at 135 K:', np.round(alpha_rss(np.array([1.10, 1.15, 1.2, 1.3, 1.5])), 3), '/cm')
    print('             at 300 K:', np.round(alpha_rss(np.array([1.10, 1.15, 1.2, 1.3, 1.5]), 300.0), 2), '/cm')
    cases = {'optimistic (low loss)': (0.03, 0.10), 'nominal': (0.10, 0.30), 'lossy': (0.30, 0.50)}
    Es = np.linspace(1.08, 1.60, 27)
    # (1) photon fate vs energy for emission uniform in depth (muon) and at the back (210Pb/Bi, recombination)
    fate = {}
    for cname, (fb, ff) in cases.items():
        fate[cname] = {}
        for src, z0 in (('uniform', None), ('back', 0.5)):
            rows = []
            for E in Es:
                zz = rng.uniform(0, D_UM, 4000) if z0 is None else z0
                ab, iso = transport(E, 4000, zz, fb, ff, rng)
                rows.append((ab, iso))
            fate[cname][src] = dict(E_eV=Es.tolist(), absorbed=[r[0] for r in rows], isolated=[r[1] for r in rows])
        print(f'{cname:22s} isolated fraction at 1.10/1.15/1.20/1.30/1.50 eV (uniform): ' +
              ' '.join(f"{np.interp(e, Es, fate[cname]['uniform']['isolated']):.2f}" for e in (1.10, 1.15, 1.2, 1.3, 1.5)), flush=True)
    out['fate'] = fate
    # (2) sources: Cherenkov photons per eV (flat spectrum in E), integrated with the isolated fraction
    def iso_per_eV_window(cname, src):
        f = fate[cname][src]; return float(np.trapezoid(f['isolated'], f['E_eV']))         # eV (effective window)
    res = {}
    mu_w = (1 - 1 / N_IDX ** 2) * D_UM * 1e-4                       # vertical muon, beta = 1: cm
    Tk, fb = bi210_spectrum()
    bi_w = float(np.trapezoid([cherenkov_path_weight(t, path_cap_cm=1.3 * D_UM * 1e-4) for t in Tk] * fb, Tk)) * 0.5   # inward half
    pb_w = 0.84 * cherenkov_path_weight(0.0300) * 0.5 + 0.16 * cherenkov_path_weight(0.0631) * 0.5 + 0.05 * cherenkov_path_weight(0.0465)
    # recombination luminescence per hole lost in the n+ back layer
    n_e = 3e20; C_aug = 2.8e-31
    rad = {f'{B:.0e}': B * n_e / (B * n_e + C_aug * n_e ** 2) for B in (2e-14, 4e-14, 8e-14)}
    Eg_b = 1.1557 - 7.021e-4 * T * T / (T + 1108.0)
    E_em = Eg_b - 0.178 + 0.09 - 0.058                              # BGN, Burstein-Moss filling, TO-phonon replica
    em = np.exp(-0.5 * ((Es - E_em) / 0.03) ** 2) + 0.15 * np.exp(-0.5 * ((Es - (E_em + 0.058)) / 0.03) ** 2)   # + no-phonon line
    em /= np.trapezoid(em, Es)
    for cname in cases:
        wu, wb = iso_per_eV_window(cname, 'uniform'), iso_per_eV_window(cname, 'back')
        fiso_rec = float(np.trapezoid(em * np.array(fate[cname]['back']['isolated']), Es))
        res[cname] = dict(iso_1e_per_vertical_muon=370 * mu_w * wu, iso_1e_per_bi210_decay=370 * bi_w * wb,
                          iso_1e_per_pb210_decay=370 * pb_w * wb, isolated_fraction_recombination_photon=fiso_rec,
                          iso_1e_per_lost_hole={k: v * fiso_rec for k, v in rad.items()})
        print(f"{cname:22s}: isolated 1e- per vertical muon {res[cname]['iso_1e_per_vertical_muon']:.2f}, per 210Bi decay "
              f"{res[cname]['iso_1e_per_bi210_decay']:.3f}, per 210Pb decay {res[cname]['iso_1e_per_pb210_decay']:.1e}; recombination: "
              f"radiative fraction {rad['4e-14']:.1e}, isolated fraction of its photons {fiso_rec:.2e}", flush=True)
    out['sources'] = res
    out['cherenkov_weights_cm'] = dict(muon=mu_w, bi210=bi_w, pb210=pb_w)
    out['recombination'] = dict(radiative_fraction=rad, E_peak_eV=E_em, Eg_bulk_eV=Eg_b)
    json.dump(out, open(os.path.join(R, 'data', 'benchmarks', 'subgap_light.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
