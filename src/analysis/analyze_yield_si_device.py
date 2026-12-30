"""Correlated-error comparison of the device-level model with the Lewis et al. (2025) VUV4 p2 data (reads yield_si_device.json).

yield_si_device.py adds every systematic in quadrature point by point (diagonal chi^2). But a device or model parameter is ONE
physical number shared by all 16 points, so its effect is fully correlated across energies and temperatures. Here each
systematic k is a nuisance with a signed 1-sigma shift vector s_k (over the 16 points), and
    chi^2 = r^T C^-1 r,   C = diag(sigma_data^2 + sigma_MC^2) + sum_k s_k s_k^T,   r = p2_model - p2_data,
which equals the chi^2 minimised over Gaussian nuisances theta_k ~ N(0, 1) (profile). Shift vectors:
  * two-sided priors (lo, hi):        s_k = (p(hi) - p(lo)) / 2
  * discrete alternatives (kpar, reflect, bgn) and bulk-model variants (all_X/optical, all_XW/vertical): s_k = p(alt) - p(central)
Also reported: the best-fit nuisance pulls theta_k (which parameter the data want moved, in units of its prior), the 3-pair test
at 7.76 eV (Lewis: p3 consistent with 0, < 1.5e-6 in their 3-parameter fit), the internal temperature scatter of the data, and
the ratio of the bulk prediction to the device prediction.
Output: data/benchmarks/yield_si_device_corr.json and latex/figures/Y_device_lewis.png
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
TEMPS = ('163K', '213K', '233K')
DISCRETE = ('kpar', 'reflect', 'bgn')


def load(tag=''):
    d = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', f'yield_si_device{tag}.json')))
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))['lewis2025_pn']
    return d, data


def load_gap(tag):
    """(device run on the +1 sigma gap chain, on the -1 sigma chain) for tag (files yield_si_device{tag}_p1/_m1.json), or None."""
    f = [os.path.join(ROOT, 'data', 'benchmarks', f'yield_si_device{tag}{s}.json') for s in ('_p1', '_m1')]
    return tuple(json.load(open(x)) for x in f) if all(os.path.exists(x) for x in f) else None


def vec(run, idx, comp=1):
    return np.array([run[T][i]['p'][comp] for T, i in idx])


def analyse(d, data, key, scale=1.0, gap=None):
    R, pri = d['raw'], d['priors']
    idx = [(T, i) for T in TEMPS for i in range(len(data[T]))]
    E = np.array([data[T][i]['E_eV'] for T, i in idx])
    y = np.array([data[T][i]['p2'] for T, i in idx]); sy = scale * np.array([data[T][i].get('p2_err', 0.0122) for T, i in idx])
    c = R[f'c|{key}']; m = vec(c, idx); sm = np.array([c[T][i]['err'][1] for T, i in idx])
    S, names = [], []
    for k, (cen, alts, applies, _) in pri.items():
        mask = np.ones(len(E), bool) if applies == 'all' else (E <= 6.0 if applies == 'le6' else E > 6.0)
        runs = [vec(R[f's|{key}|{k}|{v}'], idx) for v in alts]
        s = (runs[1] - runs[0]) / 2 if (len(alts) == 2 and k not in DISCRETE) else runs[0] - m
        S.append(np.where(mask, s, 0.0)); names.append(k)
    for lab in [k for k in R if k.startswith(f'm|{key}|')]:
        S.append(vec(R[lab], idx) - m); names.append('model:' + lab.split('|')[2])
    gap_in = False
    if gap is not None and all(f'c|{key}' in g['raw'] for g in gap):   # 2026-12-18: gap +-1 sigma chains as a nuisance (+ lattice update)
        import gap_lattice as GL
        half = (vec(gap[0]['raw'][f'c|{key}'], idx) - vec(gap[1]['raw'][f'c|{key}'], idx)) / 2
        u = [GL.update(float(T[:-1])) for T, _ in idx]
        S.append(np.array([x['ratio'] for x in u]) * half); names.append('gap')
        m = m + np.array([x['nsig'] for x in u]) * half; gap_in = True
    S = np.array(S).T                                                   # (npt, nsys)
    D = np.diag(sy ** 2 + sm ** 2)
    C = D + S @ S.T
    r = m - y
    chi2 = float(r @ np.linalg.solve(C, r))
    chi2_diag_data = float(np.sum(r ** 2 / (sy ** 2 + sm ** 2)))
    Di = np.linalg.inv(D)
    theta = np.linalg.solve(S.T @ Di @ S + np.eye(S.shape[1]), -S.T @ Di @ r)   # best-fit nuisances (units of prior sigma)
    resid = r + S @ theta
    p3 = vec(c, idx, 2)
    eta_m = np.array([1 + c[T][i]['p'][1] + 2 * c[T][i]['p'][2] for T, i in idx])
    return dict(N_s=float(key), chi2_corr=chi2, chi2_data_mc_only=chi2_diag_data, npts=len(E),
                theta={n: float(t) for n, t in zip(names, theta)}, residual_after_profile=resid.tolist(),
                E=E.tolist(), T=[T for T, _ in idx], p2_data=y.tolist(), p2_err=sy.tolist(), p2_model=m.tolist(),
                p2_sys_band=np.sqrt(np.diag(S @ S.T) + sm ** 2).tolist(), p3_model=p3.tolist(), eta_model=eta_m.tolist(),
                bulk_p2=[R['bulk'][T][i]['p'][1] for T, i in idx], gap_in_band=gap_in)


def data_T_scatter(data):
    """chi^2 of a T-independent p2 at each energy measured at all three temperatures (tests the data's own T consistency)."""
    out = {}
    for j, x in enumerate(data['163K']):
        rows = [next((r for r in data[T] if abs(r['E_eV'] - x['E_eV']) < 0.02), None) for T in TEMPS]
        if any(r is None for r in rows):
            continue
        v = np.array([r['p2'] for r in rows]); s = np.array([r.get('p2_err', 0.0122) for r in rows])
        w = 1 / s ** 2; mu = np.sum(w * v) / np.sum(w)
        out[f"{x['E_eV']:.2f}"] = dict(mean=float(mu), chi2=float(np.sum(w * (v - mu) ** 2)), dof=2)
    return out


def figure(res, best, data, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    b = res[best]
    E, T = np.array(b['E']), np.array(b['T'])
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.9), sharey=True)
    for ax, Tk in zip(axs, TEMPS):
        s = T == Tk; o = np.argsort(E[s])
        e = E[s][o]
        bulk = np.array(b['bulk_p2'])[s][o]
        ax.plot(e, bulk, ls='--', color='0.45', lw=1.6, label='bulk prediction (no device)')
        for key, col, lab in (('0', '#9aa9d6', 'device, $N_s=0$'), (best, '#2c4fa8', f'device, $N_s$={float(best):.0e} cm$^{{-3}}$')):
            r = res[key]
            mm = np.array(r['p2_model'])[s][o]; band = np.array(r['p2_sys_band'])[s][o]
            ax.plot(e, mm, color=col, lw=2, label=lab)
            if key == best:
                ax.fill_between(e, mm - band, mm + band, color=col, alpha=0.18, lw=0)
        ax.errorbar(E[s], np.array(b['p2_data'])[s], np.array(b['p2_err'])[s], fmt='o', ms=5, color='k', capsize=2,
                    label='Lewis et al. 2025 (VUV4)')
        ax.set_title(Tk.replace('K', ' K'), fontsize=11)
        ax.set_xlabel('photon energy (eV)')
        ax.grid(alpha=0.25, lw=0.6)
        for sp in ('top', 'right'):
            ax.spines[sp].set_visible(False)
    axs[0].set_ylabel('$p_2$ (two electrons per detected photon)')
    axs[0].legend(fontsize=8, frameon=False, loc='upper left')
    fig.suptitle(f"Device-level model vs Lewis $p_2$: correlated $\\chi^2$ = {b['chi2_corr']:.1f} / {b['npts']} at the preferred "
                 f"$N_s$ (band: device + model systematics)", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(path, dpi=170)


if __name__ == '__main__':
    tag = sys.argv[1] if len(sys.argv) > 1 else ''
    d, data = load(tag)
    res = {k: analyse(d, data, k) for k in d['ns']}
    for k, r in res.items():
        big = {n: round(t, 2) for n, t in sorted(r['theta'].items(), key=lambda x: -abs(x[1]))[:4]}
        p3 = [round(p, 3) for p, E in zip(r['p3_model'], r['E']) if abs(E - 7.76) < 0.02]
        print(f"N_s {float(k):8.0e}: chi2_corr {r['chi2_corr']:6.1f}/{r['npts']}  (data+MC only {r['chi2_data_mc_only']:6.1f})  "
              f"p3(7.76) {p3}  largest pulls {big}")
    best = min(res, key=lambda k: res[k]['chi2_corr'])
    scat = data_T_scatter(data)
    print('data T-consistency (chi2/2 dof of a T-independent p2):', {k: round(v['chi2'], 1) for k, v in scat.items()})
    # saturated T-independent model (free p2 per energy): the floor any T-smooth model faces; PDG-style error scale factor
    sat = sum(v['chi2'] for v in scat.values()); nfree = len({round(e, 2) for e in res[best]['E']}); dof_sat = res[best]['npts'] - nfree
    S = max(1.0, float(np.sqrt(sat / dof_sat)))
    res_S = {k: analyse(d, data, k, scale=S) for k in d['ns']}
    print(f'saturated T-independent fit: chi2 {sat:.1f} / {dof_sat} dof -> data error scale factor S = {S:.2f}')
    print('chi2_corr with S-scaled data errors:', {f'{float(k):.0e}': round(r['chi2_corr'], 1) for k, r in res_S.items()})
    eta = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))['eta_vs_E']
    b = res[best]
    for lab in ('Lewis2025_VUV4_IV_163K', 'Lewis2025_VUV4_waveform_163K'):
        ref = np.array(eta[lab])
        print(lab, ' '.join(f"{E:.2f}: data {np.interp(E, ref[:, 0], ref[:, 1]):.3f} model {em:.3f};" for E, T, em in
                            zip(b['E'], b['T'], b['eta_model']) if T == '163K' and E > 5))
    out = dict(note=__doc__.split('\n')[0], by_Ns=res, best_Ns=best, data_T_scatter=scat, saturated_chi2=sat, saturated_dof=dof_sat,
               error_scale_S=S, chi2_corr_scaled={k: r['chi2_corr'] for k, r in res_S.items()})
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', f'yield_si_device_corr{tag}.json'), 'w'), indent=1)
    figure(res, best, data, os.path.join(ROOT, 'latex', 'figures', f'Y_device_lewis{tag}.png'))
    print('best N_s', best)
