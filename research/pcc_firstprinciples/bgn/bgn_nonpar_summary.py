"""Summary of the non-parabolic band-gap narrowing (run_bgn_nonpar.py outputs) and comparison with Wagner's PL.

Inputs: results/bgn_rpa_nonpar.json (primary: direct-DFT valley DOS, tabulated shape), and, if present, the variants
results/bgn_rpa_nonpar_kane.json (one Kane alpha) and results/bgn_rpa_nonpar_ema.json (effective-mass background), plus
results/bgn_np_bands.json (band shapes) and results/bgn_vs_pl.json (Wagner, PRB 32, 1323 (1985), PL line-shape fits).

What is reported (results/bgn_nonpar_summary.json, figures/bgn_nonpar.png):
 1. Per temperature: dEg(N) parabolic vs non-parabolic, d_dEg, d_eta0 and d ln p0 = d_dEg/kT - d_eta0 at selected N.
 2. Slopes (meV/decade, straight line in log10 N over Wagner's 300 K densities 1e19-1.6e20, as calc/bgn_vs_pl.py) and offsets
    PL - ours at 8e19 and 1.5e20 cm^-3, parabolic vs non-parabolic (our narrowing at the chemical potential, as bgn_vs_pl).
 3. Wagner's protocol on simulated spectra (pl_refit.py machinery: replicas, Gaussian broadening, parabolic refit with E_F
    free at 20 K, E_F fixed from parabolic statistics with N_c = 3.1e19 at 300 K, 10 %-of-peak rule below 3e19 at 300 K).
    The 'true' spectrum here has NO exchange dispersion (rigid band shift = dEg, so the effect of the band SHAPE is
    isolated; pl_refit.py studies the exchange dispersion separately) and the electron DOS of the band model: parabolic, or
    non-parabolic with mu from the non-parabolic eta0. dEg_app = dEg - dG(fit). The difference np - par of dEg_app is the
    protocol response to the non-parabolic band; the slopes/offsets of dEg_app are compared with the PL points.
No parameter is adjusted to the PL data.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
from scipy.special import expit

HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import bgn_rpa as B  # noqa: E402
import bgn_nonpar as NP  # noqa: E402

RES = os.path.join(TOP, 'results'); FIG = os.path.join(TOP, 'figures')
RES_OUT, FIG_OUT = RES, FIG
LO, HI = 1e19, 1.6e20


def load(fn):
    p = os.path.join(RES, fn)
    return json.load(open(p)) if os.path.exists(p) else None


def series(d, T, key):
    rows = sorted(d['T'][f'{T:.0f}'], key=lambda r: r['N'])
    N = np.array([r['N'] for r in rows])
    if key in ('par', 'np'):
        return N, 1e3 * np.array([r[key]['dEg'] for r in rows])
    if key in ('eta_par', 'eta_np'):
        return N, np.array([r[key[4:]]['eta'] for r in rows])
    return N, np.array([r[key] for r in rows])


def at(N, y, x):
    return float(np.interp(np.log10(x), np.log10(N), y))


def slope(N, y):
    return float(np.polyfit(np.log10(N) - 19.5, y, 1)[0])


# ------------------------------------------------------------------------------------------------ Wagner protocol
def protocol(d, T, Ns, ES_list):
    """dEg_app for parabolic and non-parabolic true spectra (no exchange dispersion), Wagner's refit protocol at T."""
    import pl_refit as PR
    disp = NP.Dispersion.from_fit(d['dispersion']['source'], d['dispersion']['fit'])
    rows = sorted(d['T'][f'{T:.0f}'], key=lambda r: r['N'])
    Ng = np.array([r['N'] for r in rows])
    kT = B.KB * T
    reps = PR.replicas(T)
    out = []
    for N in Ns:
        rec = dict(N=float(N), fits={})
        for band in ('par', 'np'):
            dEg = 1e-3 * at(Ng, 1e3 * np.array([r[band]['dEg'] for r in rows]), N)
            eta = at(Ng, np.array([r[band]['eta'] for r in rows]), N)
            mu = eta * kT
            E = PR.egrid(mu, T, extra=0.1)
            if band == 'par':
                Ae = np.sqrt(E) * expit((mu - E) / kT)
            else:
                k3 = (disp.P(E) / disp.c) ** 1.5
                Ae = np.maximum(np.gradient(k3, E), 0) * expit((mu - E) / kT)
            rec[f'mu_{band}_meV'] = 1e3 * mu; rec[f'dEg_{band}_meV'] = 1e3 * dEg
            ES_use = ES_list if T > 100 else [0.15 * max(mu, 0.005)]
            for ES in ES_use:
                I = PR.spectrum(Ae, T, reps, ES)
                if T > 100 and N < 3e19:
                    dG = PR.ten_percent(I) + PR.PH['TO']
                    prot = 'ten_pct'
                else:
                    xd, yd = PR.data_window(I, 0.01)
                    if T > 100:
                        ft = PR.fit_wagner(xd, yd, T, reps, EF_fixed=PR.eta_wagner(N) * kT, start=dict(ES=ES))
                        prot = 'fit_EF_fixed'
                    else:
                        ft = PR.fit_wagner(xd, yd, T, reps, start=dict(EF=mu, ES=ES))
                        prot = 'fit_EF_free'
                    dG = ft['dG']
                rec['fits'][f'{band}_ES{1e3 * ES:.1f}' if T > 100 else f'{band}_ESfrac0.15'] = dict(protocol=prot, dG_meV=1e3 * dG, dEg_app=1e3 * (dEg - dG))
        out.append(rec)
        print(T, '%.2e' % N, {k: round(v['dEg_app'], 2) for k, v in rec['fits'].items()}, flush=True)
    return out


# ------------------------------------------------------------------------------------------------ main
def merge():
    """Production runs one file per temperature (bgn_rpa_nonpar_T<T>.json); merge them into results/bgn_rpa_nonpar.json."""
    import glob
    fs = sorted(glob.glob(os.path.join(RES, 'bgn_rpa_nonpar_T*.json')))
    if not fs:
        return
    out = None
    for f in fs:
        d = json.load(open(f))
        if out is None:
            out = d
        else:
            assert d['dispersion']['label'] == out['dispersion']['label'] and d['variant'] == out['variant'], f
            out['T'].update(d['T'])
    out['merged_from'] = [os.path.basename(f) for f in fs]
    json.dump(out, open(os.path.join(RES, 'bgn_rpa_nonpar.json'), 'w'), indent=1)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--inp', default=None, help='input file in results/ (default: merge bgn_rpa_nonpar_T*.json)')
    ap.add_argument('--outdir', default=None, help='write the summary json and figure here instead of results/, figures/')
    a = ap.parse_args()
    global RES_OUT, FIG_OUT
    RES_OUT, FIG_OUT = (a.outdir, a.outdir) if a.outdir else (RES, FIG)
    t0 = time.time()
    if a.inp is None:
        merge()
    d = load(a.inp or 'bgn_rpa_nonpar.json')
    var = {k: load(f'bgn_rpa_nonpar_{k}.json') for k in ('kane', 'ema', 'w18')}
    var = {k: v for k, v in var.items() if v}
    bands = load('bgn_np_bands.json')
    P = load('bgn_vs_pl.json')
    S = dict(doc=__doc__, dispersion=d['dispersion'], T={}, variants={})
    for T in sorted(float(t) for t in d['T']):
        N, par = series(d, T, 'par'); _, npv = series(d, T, 'np')
        _, ep = series(d, T, 'eta_par'); _, en = series(d, T, 'eta_np'); _, dl = series(d, T, 'd_lnp0')
        sel = [x for x in (1e18, 1e19, 3e19, 8e19, 1e20, 1.5e20, 2e20) if N.min() <= x <= N.max()]
        NN = np.logspace(np.log10(LO), np.log10(HI), 50)
        rec = dict(points={f'{x:.1e}': dict(dEg_par=at(N, par, x), dEg_np=at(N, npv, x), d_dEg=at(N, npv - par, x),
                                            eta0_par=at(N, ep, x), eta0_np=at(N, en, x), d_eta0=at(N, en - ep, x),
                                            d_lnp0=at(N, dl, x), p0_ratio=float(np.exp(at(N, dl, x)))) for x in sel},
                   slope_1e19_1p6e20_meV_per_decade=dict(par=slope(NN, [at(N, par, x) for x in NN]),
                                                         np=slope(NN, [at(N, npv, x) for x in NN])),
                   N=N.tolist(), dEg_par=par.tolist(), dEg_np=npv.tolist(), eta0_par=ep.tolist(), eta0_np=en.tolist(),
                   d_lnp0=dl.tolist(),
                   d_parts_meV={k: [r['d_parts_meV'][k] for r in sorted(d['T'][f'{T:.0f}'], key=lambda r: r['N'])]
                                for k in ('mu_x', 'mu_c', 'mu_ei', 'h_ring', 'h_ion')})
        if P and f'{T:.0f}' in P['T']:
            pts = [p for p in P['T'][f'{T:.0f}']['points'] if 0.99 * LO <= p['N'] <= HI]
            Np = np.array([p['N'] for p in pts]); y = np.array([p['pl'] for p in pts])
            rec['wagner'] = dict(N=Np.tolist(), pl=y.tolist(), slope_pl=slope(Np, y), slope_pl_err=P['T'][f'{T:.0f}']['slope_pl_err'],
                                 slope_par_at_W=slope(Np, [at(N, par, x) for x in Np]),
                                 slope_np_at_W=slope(Np, [at(N, npv, x) for x in Np]),
                                 pl_minus_par=[float(v - at(N, par, x)) for x, v in zip(Np, y)],
                                 pl_minus_np=[float(v - at(N, npv, x)) for x, v in zip(Np, y)])
        S['T'][f'{T:.0f}'] = rec
        print(T, json.dumps(rec['points'].get('1.0e+20', {})), rec['slope_1e19_1p6e20_meV_per_decade'], flush=True)
    for k, v in var.items():
        S['variants'][k] = {}
        for T in sorted(float(t) for t in v['T']):
            N, par = series(v, T, 'par'); _, npv = series(v, T, 'np'); _, dl = series(v, T, 'd_lnp0')
            _, de = series(v, T, 'd_eta0')
            S['variants'][k][f'{T:.0f}'] = dict(dispersion=v['dispersion']['label'], variant=v['variant'], N=N.tolist(),
                                               d_dEg=(npv - par).tolist(), d_eta0=de.tolist(), d_lnp0=dl.tolist())
    # Wagner protocol (20 K and 300 K, where both band models are available)
    S['protocol'] = {}
    if P:
        for T in (20.0, 300.0):
            if f'{T:.0f}' not in d['T']:
                continue
            Wn = sorted({p['N'] for p in P['T'][f'{T:.0f}']['points'] if 0.99 * LO <= p['N'] <= HI} |
                        {float(x) for x in np.logspace(19, np.log10(2e20), 7)})
            recs = protocol(d, T, Wn, [0.010, 0.020, 0.030])
            S['protocol'][f'{T:.0f}'] = recs
            Wp = np.array([p['N'] for p in P['T'][f'{T:.0f}']['points'] if 0.99 * LO <= p['N'] <= HI])
            summ = {}
            for key in recs[0]['fits']:
                Ns_ = np.array([r['N'] for r in recs]); y = np.array([r['fits'][key]['dEg_app'] for r in recs])
                summ[key] = dict(slope_at_W=slope(Wp, [at(Ns_, y, x) for x in Wp]),
                                 at_8e19=at(Ns_, y, 8e19), at_1p5e20=at(Ns_, y, 1.5e20))
            S['protocol'][f'{T:.0f}_summary'] = summ
    # band shape summary
    if bands:
        S['bands'] = {s: dict(ml=bands[s]['ml'], mt=bands[s]['mt'], E_X_meV=bands[s]['E_X_minus_CBM_meV'],
                              fits={k: {kk: vv for kk, vv in f.items() if kk in ('s0', 'a', 'alpha', 'max_rel_err_N', 's_rel', 'knots')}
                                    for k, f in bands[s]['fits'].items()},
                              directional={k: v['alpha_kane'] for k, v in bands[s]['directional'].items()},
                              Nc_check=bands[s].get('Nc_check')) for s in bands if isinstance(bands[s], dict) and 'fits' in bands[s]}
    S['runtime_s'] = time.time() - t0
    json.dump(S, open(os.path.join(RES_OUT, 'bgn_nonpar_summary.json'), 'w'), indent=1, default=float)
    plot(S, bands)
    print('done %.0f s' % (time.time() - t0))


def plot(S, bands):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    sd = os.path.join(os.path.dirname(os.path.expandvars(os.environ.get('DMT_WORK', ''))), 'paper_style')
    try:
        sys.path.insert(0, sd)
        import paperstyle as PS
        PS.apply(); K, BLUE, RED, GREY = PS.K, PS.BLUE, PS.VERM, PS.GREY
        tag = PS.panel
    except Exception:                                                   # self-contained fallback with the same conventions
        matplotlib.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10', 'DejaVu Serif'], 'mathtext.fontset': 'cm',
                                    'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False, 'font.size': 8,
                                    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
                                    'legend.frameon': False, 'savefig.dpi': 300})
        K, BLUE, RED, GREY = '#000000', '#1f5fa8', '#c0392b', '#7a7a7a'
        tag = lambda ax, l: ax.text(0.0, 1.015, f'({l})', transform=ax.transAxes, ha='left', va='bottom')
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.0))
    # (a), (b): dEg vs N at 300 and 20 K
    for ax, T, lt in ((axs[0, 0], '300', 'a'), (axs[0, 1], '20', 'b')):
        if T not in S['T']:
            ax.set_visible(False); continue
        r = S['T'][T]; N = np.array(r['N'])
        ax.plot(N, r['dEg_np'], color=K, lw=1.2, label='non-parabolic band')
        ax.plot(N, r['dEg_par'], color=BLUE, lw=1.0, ls='--', label='parabolic valleys')
        pr = S.get('protocol', {}).get(T)
        if pr:
            key = 'np_ES20.0' if T == '300' else 'np_ESfrac0.15'
            ax.plot([p['N'] for p in pr], [p['fits'][key]['dEg_app'] for p in pr], color=RED, lw=1.0, ls='-.',
                    label="non-parabolic, Wagner's PL analysis")
        if 'wagner' in r:
            ax.errorbar(r['wagner']['N'], r['wagner']['pl'], yerr=10.0, fmt='o', color=GREY, ms=3, mfc='white',
                        label='PL, Wagner (1985)')
        ax.set_xscale('log'); ax.set_xlim(1e18, 3e20); ax.set_ylim(0, None)
        ax.set_xlabel(r'donor density $N$ (cm$^{-3}$)'); ax.set_ylabel(r'band-gap narrowing $\Delta E_g$ (meV)')
        ax.text(0.97, 0.05, f'{T} K', transform=ax.transAxes, ha='right', va='bottom')
        ax.legend(loc='upper left', fontsize=6.5); tag(ax, lt)
    # (c): kT d ln p0 = d(dEg) - kT d(eta0): the change of the effective narrowing seen by p0 (meV), and its eta0 part at 300 K
    ax = axs[1, 0]
    for T, col in (('300', K), ('135', BLUE), ('20', RED)):
        if T not in S['T']:
            continue
        r = S['T'][T]
        ax.plot(r['N'], 1e3 * B.KB * float(T) * np.array(r['d_lnp0']), color=col, lw=1.1, label=f'{T} K')
    if '300' in S['T']:
        r = S['T']['300']
        ax.plot(r['N'], -1e3 * B.KB * 300 * (np.array(r['eta0_np']) - np.array(r['eta0_par'])), color=GREY, lw=1.0, ls='--',
                label=r'$-k_BT\,\Delta\eta_0$ part, 300 K')
    ax.axhline(0, color=GREY, lw=0.5)
    ax.set_xscale('log'); ax.set_xlim(1e17, 5e20)
    ax.set_xlabel(r'donor density $N$ (cm$^{-3}$)')
    ax.set_ylabel(r'$k_BT\,\Delta \ln p_0$, non-parabolic $-$ parabolic (meV)')
    ax.legend(loc='upper left', fontsize=6.5); tag(ax, 'c')
    # (d): density-of-states mass of one valley, m_DOS(E) = hbar^2 k_eq(E)^2 / 2E (k_eq: radius of the sphere holding the same
    # number of states below E), first-principles sources vs the dispersion used here and the parabolic valley
    ax = axs[1, 1]
    if bands:
        for s, col, lab, lw in (('dft', K, 'direct DFT valley box', 1.2), ('wannier18', RED, '18-function Wannier model', 0.9)):
            if s in bands:
                b = bands[s]; E = np.array(b['E'])
                ax.plot(1e3 * E, b['md'] * np.array(b['s']), color=col, lw=lw, label=lab)
        lab_d = S['dispersion']['label']
        disp = NP.Dispersion.from_fit(S['dispersion']['source'], S['dispersion']['fit'])
        E = np.linspace(1e-4, 0.4, 400)
        ax.plot(1e3 * E, B.MD * disp.P(E) / E, color=BLUE, lw=1.0, ls='--', label='this calculation (%s)' % lab_d.replace('_', ' '))
        ax.axhline(B.MD, color=GREY, lw=0.8, label='parabolic valley')
        if 'dft' in bands:
            ax.axvline(bands['dft']['E_X_minus_CBM_meV'], color=GREY, lw=0.5, ls=':')
            ax.text(bands['dft']['E_X_minus_CBM_meV'] + 4, B.MD * 1.01, r'$E_X$', color=GREY)
    ax.set_xlim(0, 400); ax.set_xlabel(r'energy above the valley minimum $E$ (meV)')
    ax.set_ylabel(r'density-of-states mass per valley ($m_0$)')
    ax.legend(loc='upper left', fontsize=6.5); tag(ax, 'd')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_OUT, 'bgn_nonpar.png'), dpi=300)


if __name__ == '__main__':
    main()
