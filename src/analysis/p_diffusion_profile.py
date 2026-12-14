"""Phosphorus profile in the Si bulk from the in-situ doped polysilicon gettering layer, from diffusion theory. 2026-11-26.

The user's stack: the inner ISDP gettering layer lies directly on the high-resistivity Si, and phosphorus diffuses from it into the
bulk during the later high-temperature steps; SIMS sees the resulting tail. Here the tail is PREDICTED as a function of the thermal
budget, then fed to the back-contact collection model (dmtargets.cce_models, H4 = Fermi-Dirac + Mott-transition ionization +
many-body band-gap narrowing, 135 K, ohmic poly S = s_ohmic(T)) and compared with the Fe-55 crossings 10/50/90 % at 1.7/3.1/4.0 um
from the OUTER surface = FE55_SI_UM = 0.25/1.65/2.55 um below the poly/Si interface (until 2026-12-14: applied at z', S = 1e5).

Diffusion (1D, implicit finite volume, the poly/Si interface held at the source concentration C_s, zero flux deep inside):
  * Fair's vacancy-charge-state model: D = h (D0 + D- n/ni + D= (n/ni)^2), with D0 = 3.85 exp(-3.66/kT), D- = 4.44 exp(-4.0/kT),
    D= = 44.2 exp(-4.37/kT) cm^2/s; h = 1 + n / sqrt(n^2 + 4 ni^2) the built-in-field enhancement; n = C (full activation);
    ni = 3.87e16 T^1.5 exp(-7020/T) cm^-3 (T in K at the anneal);
  * 'fair_tsai' variant: below n_e = 4.65e21 exp(-0.39/kT) the tail diffuses with the enhanced
    D_tail = D0 + D- (C_s^3 / (n_e^2 ni)) (1 + exp(0.3/kT)): the kink-and-tail of P diffused from a high-concentration source.
Scan: C_s 1e20 / 3e20, anneal 850-1050 C, 10-600 min. One equivalent anneal stands for the whole post-poly thermal budget.
Output: data/pcc/p_diffusion_profile.json (profiles, e-fold lengths, H4 crossings, 210Pb point feed, best match), figure
latex/figures/p_diffusion_profile.png
"""
import json, os, sys
import numpy as np
from scipy.linalg import solve_banded
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
from dmtargets.cce_models import FE55_SI_UM, cce, crossings, N_BULK, s_ohmic    # noqa: E402
from dmtargets.pcc_background import pcc_ne_spectrum_profile   # noqa: E402

KB = 8.617333e-5
TGT = np.array(FE55_SI_UM)
S_OHM = s_ohmic(135.0)
ZMAX, NZ = 12.0, 1201
zg = np.linspace(0, ZMAX, NZ)                                 # um


def ni(T):
    return 3.87e16 * T ** 1.5 * np.exp(-7020.0 / T)


def diffusivity(C, T, model, Cs):
    kT = KB * T; n_i = ni(T); x = C / n_i
    D0, Dm, Dmm = 3.85 * np.exp(-3.66 / kT), 4.44 * np.exp(-4.0 / kT), 44.2 * np.exp(-4.37 / kT)
    h = 1 + C / np.sqrt(C ** 2 + 4 * n_i ** 2)
    D = h * (D0 + Dm * x + Dmm * x ** 2)
    if model == 'fair_tsai':
        ne = 4.65e21 * np.exp(-0.39 / kT)
        Dt = D0 + Dm * (Cs ** 3 / (ne ** 2 * n_i)) * (1 + np.exp(0.3 / kT))
        D = np.where(C < ne, np.maximum(D, Dt), D)
    return D * 1e8                                             # um^2/s


def diffuse(T_C, t_min, Cs=3e20, model='fair', nt=400):
    T = T_C + 273.15
    C = np.full(NZ, N_BULK); C[0] = Cs
    h = zg[1] - zg[0]
    tt = np.geomspace(1.0, t_min * 60.0, nt); dts = np.diff(np.concatenate([[0.0], tt]))
    for dt in dts:
        D = diffusivity(C, T, model, Cs)
        Df = 0.5 * (D[1:] + D[:-1]) / h ** 2 * dt
        A = np.zeros((3, NZ)); b = C.copy()
        A[1] = 1.0
        A[1, :-1] += Df; A[1, 1:] += Df
        A[0, 1:] = -Df; A[2, :-1] = -Df
        A[1, 0] = 1.0; A[0, 1] = 0.0; b[0] = Cs                # Dirichlet at the poly/Si interface
        C = solve_banded((1, 1), A, b)
        C = np.maximum(C, N_BULK)
    return C


def efold(C, lo, hi):
    """e-fold length (um) of the profile between concentrations hi and lo."""
    zz = [float(np.interp(-np.log(c), -np.log(np.maximum(C, 1)), zg)) for c in (hi, lo)]
    return (zz[1] - zz[0]) / np.log(hi / lo)


def main():
    zc = np.linspace(0, 8, 1601)
    out = dict(doc=__doc__.split('Output')[0].strip(), runs=[])
    best = None
    for model in ('fair', 'fair_tsai'):
        for Cs in (1e20, 3e20):
            for T_C in (850, 900, 950, 1000, 1050):
                for t in (10, 30, 60, 120, 300, 600):
                    C = diffuse(T_C, t, Cs, model)
                    tab = (zg[C > 2 * N_BULK], C[C > 2 * N_BULK])
                    if len(tab[0]) < 3:
                        continue
                    phi = cce('H4', zc, S_cm_s=S_OHM, table=tab)
                    cr = np.array(crossings(zc, phi))
                    rms = float(np.sqrt(np.nanmean((cr - TGT) ** 2))) if np.all(np.isfinite(cr)) else float('nan')
                    z1e18 = float(np.interp(-np.log(1e18), -np.log(np.maximum(C, 1)), zg))
                    row = dict(model=model, Cs=Cs, T_C=T_C, t_min=t, crossings=cr.tolist(), rms_um=rms, z_at_1e18_um=z1e18,
                               efold_3e20_3e19=efold(C, 3e19, min(Cs, 3e20) * 0.999) if Cs > 3e19 else None,
                               efold_3e19_3e18=efold(C, 3e18, 3e19), eta0=float(phi[0]))
                    out['runs'].append(row)
                    print(f"{model:9s} Cs {Cs:.0e} {T_C} C {t:4d} min: 1e18 at {z1e18:5.2f} um, e-folds "
                          f"{row['efold_3e20_3e19'] or 0:.2f}/{row['efold_3e19_3e18']:.2f} um, H4 crossings "
                          f"{cr[0]:.2f}/{cr[1]:.2f}/{cr[2]:.2f} (rms {rms:.2f})", flush=True)
                    if np.isfinite(rms) and (best is None or rms < best[0]):
                        best = (rms, row, C, phi)
    rms, row, C, phi = best
    # refine the best case's time at fixed T, model, Cs
    for t in np.geomspace(max(row['t_min'] / 3, 2), row['t_min'] * 3, 13):
        C2 = diffuse(row['T_C'], float(t), row['Cs'], row['model'])
        tab = (zg[C2 > 2 * N_BULK], C2[C2 > 2 * N_BULK])
        p2 = cce('H4', zc, S_cm_s=S_OHM, table=tab); c2 = np.array(crossings(zc, p2))
        r2 = float(np.sqrt(np.mean((c2 - TGT) ** 2)))
        if r2 < rms:
            rms, C, phi = r2, C2, p2
            row = dict(row, t_min=float(t), crossings=c2.tolist(), rms_um=r2, eta0=float(p2[0]),
                       efold_3e19_3e18=efold(C2, 3e18, 3e19))
    PB = 56e-9 * 86400 * 38.0 / (2.33 * 38.0 * 0.0675 / 1000.0) * 365.25          # as analysis/pcc_cce_models.py
    srcs = [dict(kind='surface', rate_per_kg_year=PB, lambda_um=3.0, E_lo_eV=1000.0, E_hi_eV=60000.0)]
    pm = np.maximum.accumulate(phi) + 1e-12 * np.arange(len(phi))
    feed = np.asarray(pcc_ne_spectrum_profile(srcs, lambda e, _p=pm: np.interp(e, _p, zc), kmax=30, nE=60)['total'])
    out['best'] = dict(row, profile_z_um=zg.tolist(), profile_N=C.tolist(), cce_z_um=zc.tolist(), cce=phi.tolist(),
                       pb210_points_1to5=float(np.sum(feed[1:6])) if feed is not None else None)
    print('BEST:', {k: v for k, v in row.items()}, flush=True)
    json.dump(out, open(os.path.join(R, 'data', 'pcc', 'p_diffusion_profile.json'), 'w'), indent=1)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for T_C, t in ((900, 60), (950, 60), (1000, 60), (row['T_C'], row['t_min'])):
        ax[0].semilogy(zg, diffuse(T_C, t, row['Cs'], row['model']), label=f'{T_C} C, {t:.0f} min')
    ax[0].set_xlim(0, 6); ax[0].set_ylim(1e14, 1e21); ax[0].set_xlabel("depth below the poly/Si interface (um)")
    ax[0].set_ylabel('P (cm$^{-3}$)'); ax[0].legend(fontsize=8); ax[0].set_title(f"{row['model']}, C$_s$ {row['Cs']:.0e}")
    ax[1].plot(zc, phi, label='H4 with the diffused profile'); ax[1].plot(TGT, [0.1, 0.5, 0.9], 'ko', label='Fe-55 points (outer depth - 1.45 um)')
    ax[1].set_xlim(0, 6); ax[1].set_xlabel("depth z' (um)"); ax[1].set_ylabel('collection'); ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(R, 'latex', 'figures', 'p_diffusion_profile.png'), dpi=150)


if __name__ == '__main__':
    main()
