"""Doping tail: phosphorus in-diffusion from the back poly, calibrated on the measured SIMS only, then used to PREDICT the profile
beyond the end of the SIMS (where the collection curve rises from 50 to 90 %).

Why: the current-CCD SIMS ends 0.97 um into the silicon (outer depth 2.42 um, ~3e19 cm^-3). Everything deeper, down to the
depleted bulk, has so far been a pure exponential with the e-fold of the last 0.8 um of SIMS (0.46 um). The 10/50/90 % spacing
depends on that tail.

Method (no Fe-55 input anywhere):
- diffusion theory: Fair's vacancy-charge-state model, and Fair-Tsai with the kink-and-tail enhancement for P from a
  high-concentration source (src/analysis/p_diffusion_profile.py; diffusivities from the literature, not fitted here);
- source: the poly/Si interface held at C_s = the SIMS value at the interface (smoothed), or 3e20 (the poly plateau);
- one equivalent anneal (T, t) stands for the whole post-poly thermal budget. For each T the time t is fitted to the SIMS
  inside the silicon (rms of log10 N, from 0.05 um to the SIMS end). T itself is not known: the spread over T = 800-1050 C
  and over the two models is the systematic of the prediction.
- benchmark: the same procedure on the old-CCD EAG 2019 SIMS. Calibrate on its top part only
  (N >= 3e19, as for the current CCD), predict the rest and compare with the measurement.
- the predicted tails go into our first-principles collection model (H4, 135 K, as in compare_paula_recomputed.py).

Writes results/p_tail.json, figures/p_tail.png.
"""
import importlib.util
import json
import os
import sys

import numpy as np
from scipy.optimize import minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, TOP)
import compare_paula_recomputed as r  # noqa: E402
from compare_paula import cm, pc  # noqa: E402

spec = importlib.util.spec_from_file_location('pdp', os.path.join(pc.ROOT, 'src', 'analysis', 'p_diffusion_profile.py'))
pdp = importlib.util.module_from_spec(spec); spec.loader.exec_module(pdp)
zg = pdp.zg                                      # 0-12 um below the poly/Si interface, 10 nm
TS = (800, 850, 900, 950, 1000, 1050)
MODELS = ('fair', 'fair_tsai')


def sims_in_si(path, d0, z_end):
    d = json.load(open(path)); z, N = np.array(d['depth_um']), np.array(d['P_cm3'])
    lg = np.convolve(np.log(N), np.ones(5) / 5, mode='same')
    m = (z >= d0) & (z <= z_end)
    return z[m] - d0, np.exp(lg[m])


def misfit(C, zs, Ns, zmin=0.05):
    m = zs >= zmin
    return float(np.sqrt(np.mean((np.log10(np.interp(zs[m], zg, np.maximum(C, 1.0))) - np.log10(Ns[m])) ** 2)))


def calibrate(zs, Ns, Cs, model, T):
    f = lambda lt: misfit(pdp.diffuse(T, 10 ** lt, Cs, model, nt=200), zs, Ns)
    grid = np.linspace(-0.5, 5.5, 61)                     # global grid in log10(t / min), then a local refinement
    vals = [f(x) for x in grid]; i = int(np.argmin(vals))
    res = minimize_scalar(f, bounds=(grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]), method='bounded',
                          options=dict(xatol=0.005))
    t = 10 ** res.x
    return t, res.fun, pdp.diffuse(T, t, Cs, model, nt=400)


def depth_at(C, N):
    return float(np.interp(-np.log(N), -np.log(np.maximum(C, 1.0)), zg))


def main():
    out = {'doc': __doc__.split('Writes')[0].strip()}
    pc.set_bgn(pc.BGN_DEFAULT); Cfp = r.auger_C()
    # ---- current CCD ----
    p_cur = os.path.join(pc.ROOT, 'data', 'pcc', 'sims_back_P_digitized.json')
    zs, Ns = sims_in_si(p_cur, cm.D_STACK_UM, cm.SIMS_END_UM)
    Cs_sims = float(Ns[0])
    base = cm.sims_doping_table(r.lam_tail(p_cur, cm.SIMS_END_UM), z_grid=r.ZG)
    phi0 = r.run('H4', base, 'fp', Cfp)
    out['current'] = {'Cs_sims': Cs_sims, 'sims_end_si_um': float(zs[-1]),
                      'exp_tail': dict(crossings_outer=r.cp.cross(r.ZG + cm.D_STACK_UM, phi0),
                                       z_1e18=depth_at(np.interp(zg, base[0], base[1]), 1e18)), 'runs': []}
    print('exp tail:', out['current']['exp_tail'], flush=True)
    keep = {}
    for model in MODELS:
        for Cs in (Cs_sims, 3e20):
            for T in TS:
                t, err, C = calibrate(zs, Ns, Cs, model, T)
                # SIMS inside its range, diffusion beyond: the prediction only replaces the extrapolated tail
                Cj = np.where(zg <= zs[-1], np.exp(np.interp(zg, zs, np.log(Ns))), C)
                tab = (zg, np.maximum(Cj - cm.N_BULK, 1.0))
                phi = r.run('H4', tab, 'fp', Cfp)
                cr = r.cp.cross(r.ZG + cm.D_STACK_UM, phi)
                row = dict(model=model, Cs=Cs, T_C=T, t_min=t, sims_rms_log10=err, z_1e18=depth_at(C, 1e18),
                           z_1e17=depth_at(C, 1e17), z_1e16=depth_at(C, 1e16), crossings_outer=cr,
                           efold_3e19_3e18=pdp.efold(C, 3e18, 3e19), efold_3e18_3e17=pdp.efold(C, 3e17, 3e18))
                out['current']['runs'].append(row); keep[(model, Cs, T)] = (C, phi)
                print(f"{model:9s} Cs {Cs:.1e} {T} C t {t:8.1f} min  SIMS rms {err:.3f} dex  1e18 at {row['z_1e18']:.2f} um"
                      f"  e-folds {row['efold_3e19_3e18']:.2f}/{row['efold_3e18_3e17']:.2f}  crossings "
                      + '/'.join(f'{x:.2f}' for x in cr), flush=True)
    # ---- benchmark: old CCD (EAG 2019), calibrate on N >= 3e19 only, predict the rest ----
    p_eag = r.eag_json()
    zE, NE = sims_in_si(p_eag, r.EAG_SI0, r.EAG_END)
    top = NE >= 3e19
    out['benchmark_eag'] = {'calib_to_si_um': float(zE[top][-1]), 'runs': []}
    bench = {}
    for model in MODELS:
        for T in TS:
            t, err, C = calibrate(zE[top], NE[top], float(NE[0]), model, T)
            pred = np.interp(zE[~top], zg, np.maximum(C, 1.0))
            dex = np.log10(pred) - np.log10(NE[~top])
            row = dict(model=model, T_C=T, t_min=t, calib_rms_log10=err, pred_rms_log10=float(np.sqrt(np.mean(dex ** 2))),
                       pred_bias_log10=float(np.mean(dex)), z_1e18_pred=depth_at(C, 1e18),
                       z_1e18_meas=float(np.interp(-np.log(1e18), -np.log(NE), zE)))
            out['benchmark_eag']['runs'].append(row); bench[(model, T)] = C
            print(f"EAG {model:9s} {T} C t {t:8.1f} min  calib {err:.3f} dex  predicted tail rms {row['pred_rms_log10']:.3f}"
                  f" dex (bias {row['pred_bias_log10']:+.3f})  1e18 at {row['z_1e18_pred']:.2f} vs {row['z_1e18_meas']:.2f} um",
                  flush=True)
    json.dump(out, open(os.path.join(TOP, 'results', 'p_tail.json'), 'w'), indent=1)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 5))
    cols = dict(zip(TS, plt.cm.viridis(np.linspace(0, 0.9, len(TS)))))
    for T in TS:
        C, phi = keep[('fair_tsai', Cs_sims, T)]
        ax[0].semilogy(zg, C, color=cols[T], lw=1.4, label=f'Fair–Tsai, {T} °C')
        ax[2].plot(r.ZG + cm.D_STACK_UM, phi, color=cols[T], lw=1.4)
        C2, _ = keep[('fair', Cs_sims, T)]
        ax[0].semilogy(zg, C2, color=cols[T], lw=1, ls=':')
    ax[0].semilogy(np.array(base[0]), base[1], 'r--', lw=1.5, label='current: SIMS + exponential tail')
    ax[0].semilogy(zs, Ns, 'k', lw=3, label='SIMS (current CCD)')
    ax[0].set_xlim(0, 5); ax[0].set_ylim(1e15, 5e20); ax[0].set_xlabel('depth below the poly/Si interface (µm)')
    ax[0].set_ylabel('phosphorus (cm$^{-3}$)'); ax[0].set_title('(a) current CCD: calibrated on the SIMS (black)', fontsize=10.5)
    ax[0].legend(fontsize=7.5); ax[0].grid(alpha=0.3, which='both')
    for T in TS:
        ax[1].semilogy(zg, bench[('fair_tsai', T)], color=cols[T], lw=1.4)
        ax[1].semilogy(zg, bench[('fair', T)], color=cols[T], lw=1, ls=':')
    ax[1].semilogy(zE[top], NE[top], 'k', lw=3, label='used for calibration')
    ax[1].semilogy(zE[~top], NE[~top], color='#d62728', lw=3, label='measured, NOT used (prediction test)')
    ax[1].set_xlim(0, 5); ax[1].set_ylim(1e15, 5e20); ax[1].set_xlabel('depth below the poly/Si interface (µm)')
    ax[1].set_title('(b) benchmark: old CCD (EAG 2019)', fontsize=10.5); ax[1].legend(fontsize=8); ax[1].grid(alpha=0.3, which='both')
    ax[2].plot(r.ZG + cm.D_STACK_UM, phi0, 'r--', lw=1.5, label='exponential tail (before)')
    ax[2].plot(cm.FE55_OUTER_UM, (0.1, 0.5, 0.9), 'ko', ms=7, mfc='w', mew=1.8, label='Fe-55 points')
    ax[2].set_xlim(1.2, 6.5); ax[2].set_ylim(-0.02, 1.04); ax[2].set_xlabel('depth from the outer back surface (µm)')
    ax[2].set_ylabel('collection probability'); ax[2].set_title('(c) collection with the diffusion tails (Fair–Tsai)', fontsize=10.5)
    ax[2].legend(fontsize=8); ax[2].grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'p_tail.png'), dpi=150)


if __name__ == '__main__':
    main()
