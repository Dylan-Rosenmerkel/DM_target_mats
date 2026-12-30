"""Near-threshold Si yield with the published full-band impact-ionization rates (dmtargets.ii_published: Kamakura et al. 1994
electrons, Kunikiyo et al. 1996 holes; checked against QSGW, Kotani & van Schilfgaarde PRB 81, 125201) versus the loss-function
rate, with first-principles (EPW) phonon rates and nothing fitted (docs/theory/ionization_fp_plan_2026-12-15.md, section 8).

Variants (all: EPW phonons at T, Varshni E_g(T), fC momentum factor + loss table, discrete phonons, vertical first pair):
  lf          loss-function rate (Ritchie/Penn) x fC                         -- the 2026-12-16 baseline
  pub         published full-band rates below their crossing with lf (~8 eV), lf above
  pub_e       published rate for electrons only (holes lf)
  pub_h       published rate for holes only (electrons lf)
  pub_shift   pub with thresholds moved by E_g(T) - 1.12 eV (our assumption, sensitivity only)
Benchmarks: Lewis 2025 p2 at 163/213/233 K (E >= 4.5 eV rms), eps and Fano at 150 eV (vs Botti 2022 3.71 +- 0.08 eV at 130 K;
Rodrigues 2020 3.749 eV, F 0.119 at 123 K), Bauer & Ludeke 1994 BEEM electron quantum yield (300 K), Canfield 1998 eta (300 K).
Outputs: data/benchmarks/yield_si_published_rate.json, latex/figures/Y_published_rate.png
Usage: python src/analysis/yield_si_published_rate.py [--events 3000]
"""
import argparse, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402
import dmtargets.ii_published as IP                        # noqa: E402

OUT = os.path.join(ROOT, 'data', 'benchmarks', 'yield_si_published_rate.json')
FIG = os.path.join(ROOT, 'latex', 'figures', 'Y_published_rate.png')
VARIANTS = {'lf': None, 'pub': 'published', 'pub_e': ('published', 0), 'pub_h': ('published', 1),
            'pub_shift': {'shift_with_gap': True}}


def build(T, variant, ctx, seed=7, first_pair=True):
    from dmtargets.ionization import CascadeELF
    from dmtargets.first_pair import QSplit
    Tf, tab = ctx['tables'](T)
    Eg = ctx['Y'].eg_varshni(Tf)
    E, nv, recip, _, f0, fC, lt = ctx['inp']
    d = ctx['d']
    spec = VARIANTS[variant]
    orig = IP.blend
    if isinstance(spec, tuple):                                    # one carrier only
        keep = spec[1]
        IP.blend = lambda E_, g, kind, **k: orig(E_, g, kind, **k) if kind == keep else (g, None)
        spec = spec[0]
    try:
        mc = CascadeELF(ctx['m'], d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, 0.063, 7.65e8, d['V'], 2.329, seed=seed,
                        effective_mass=True, ii_factor=fC, loss_table=lt, discrete_phonons=True, T_K=Tf,
                        first_pair=QSplit(E, nv, Eg, mode='vertical', seed=11) if first_pair else None,
                        phonon_rates={k: tab[k] for k in (0, 1)}, ii_rate=spec)
    finally:
        IP.blend = orig
    return mc, Tf, Eg


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--events', type=int, default=3000); a = ap.parse_args()
    import yield_si_temperature as Y
    from yield_variants import si_inputs
    from yield_fit_v2 import load
    from dmtargets.material_response import MaterialResponse
    temps, tables = Y.epw_inputs()
    ctx = dict(Y=Y, tables=tables, inp=si_inputs(), d=load('Si'),
               m=MaterialResponse.load(dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')))
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))
    bl = np.array(data['electron_injection_qy']['BauerLudeke1994_BEEM'])
    Eb = np.round(np.arange(2.0, 7.01, 0.5), 2); blq = np.interp(Eb, bl[:, 0], bl[:, 1])
    n = a.events
    res = dict(note=__doc__.split('\n')[0], refs=IP.REFS, params={str(k): v for k, v in IP.PARAMS.items()},
               beem=dict(E=Eb.tolist(), data=blq.tolist()), variants={})
    for v in VARIANTS:
        r = dict(lewis={}, rms={})
        for T in (163.0, 213.0, 233.0):
            mc, Tf, Eg = build(T, v, ctx, seed=int(T) + 7)
            rows = [dict(E=x['E_eV'], data_p2=x['p2'], p2=float((mc.pairs(x['E_eV'], n) == 2).mean()))
                    for x in data['lewis2025_pn'][f'{int(T)}K']]
            r['lewis'][f'{int(T)}K'] = rows
            r['rms'][f'{int(T)}K'] = float(np.sqrt(np.mean([(x['p2'] - x['data_p2']) ** 2 for x in rows if x['E'] >= 4.5])))
            if T == 163.0:
                hi = mc.pairs(150.0, n)
                r['eps_150'], r['fano_150'] = float(150.0 / hi.mean()), float(hi.var() / hi.mean())
                r['ii_cross_eV'] = {str(k): x for k, x in getattr(mc, 'ii_cross', {}).items()}
                r['rates_163K'] = dict(E=mc._grid[::4].tolist(), ee_e=mc._rate_ee[0][::4].tolist(), ee_h=mc._rate_ee[1][::4].tolist(),
                                       ph_e=mc._rate_em[0][::4].tolist(), ph_h=mc._rate_em[1][::4].tolist())
        r['rms_all'] = float(np.sqrt(np.mean([r['rms'][t] ** 2 for t in r['rms']])))
        mc, Tf, Eg = build(300.0, v, ctx, seed=5, first_pair=False)
        qy = np.array([mc.pairs(e, n, inject=0).mean() for e in Eb])
        r['beem_qy'] = qy.tolist(); r['beem_rms'] = float(np.sqrt(np.mean((qy - blq) ** 2)))
        mc, Tf, Eg = build(300.0, v, ctx, seed=9)
        cf = data['eta_vs_E']['Canfield1998_300K']
        r['canfield'] = [dict(E=e, data_eta=eta, eta=float(mc.pairs(e, n // 2).mean())) for e, eta in cf]
        r['canfield_rms'] = float(np.sqrt(np.mean([(x['eta'] - x['data_eta']) ** 2 for x in r['canfield']])))
        res['variants'][v] = r
        print(f'{v:10s} p2 rms 163/213/233 ' + '/'.join(f'{r["rms"][t]:.3f}' for t in r['rms']) +
              f'  eps150 {r["eps_150"]:.3f} F {r["fano_150"]:.3f}  BEEM rms {r["beem_rms"]:.3f}  Canfield rms {r["canfield_rms"]:.3f}',
              flush=True)
    json.dump(res, open(OUT, 'w'), indent=1)
    plot(res)


def plot(res):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    col = {'lf': '#c0392b', 'pub': '#1f6fb2', 'pub_e': '#7f7f7f', 'pub_h': '#b8860b'}
    lab = {'lf': 'loss function x fC', 'pub': 'published full-band', 'pub_e': 'published e only', 'pub_h': 'published h only'}
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
    R = res['variants']['lf']['rates_163K']; P = res['variants']['pub']['rates_163K']; E = np.array(R['E'])
    for k, c, ls in (('ee_e', 'electron', '-'), ('ee_h', 'hole', '--')):
        ax[0].semilogy(E, R[k], ls, color=col['lf'], lw=1.6, label=f'{c}, loss function x fC')
        ax[0].semilogy(E, P[k], ls, color=col['pub'], lw=1.6, label=f'{c}, Kamakura 1994 / Kunikiyo 1996')
    ax[0].semilogy(E, R['ph_e'], ':', color='k', lw=1.2, label='phonon (EPW), electron')
    ax[0].set(xlim=(1, 9), ylim=(1e9, 2e15), xlabel='carrier kinetic energy (eV)', ylabel='rate (1/s)')
    ax[0].legend(fontsize=7, frameon=False)
    for v in ('lf', 'pub', 'pub_e', 'pub_h'):
        rows = res['variants'][v]['lewis']['163K']
        ax[1].plot([x['E'] for x in rows], [x['p2'] for x in rows], 'o-', ms=4, lw=1.4, color=col[v],
                   label=f'{lab[v]} (rms {res["variants"][v]["rms"]["163K"]:.3f})')
    rows = res['variants']['lf']['lewis']['163K']
    ax[1].plot([x['E'] for x in rows], [x['data_p2'] for x in rows], 's', color='k', ms=6, label='Lewis 2025, 163 K')
    ax[1].set(xlabel='photon energy (eV)', ylabel='p2'); ax[1].legend(fontsize=7, frameon=False)
    b = res['beem']
    for v in ('lf', 'pub', 'pub_e', 'pub_h'):
        ax[2].plot(b['E'], res['variants'][v]['beem_qy'], 'o-', ms=4, lw=1.4, color=col[v], label=lab[v])
    ax[2].plot(b['E'], b['data'], 's', color='k', ms=6, label='Bauer & Ludeke 1994 (BEEM)')
    ax[2].set(xlabel='injected electron energy above CBM (eV)', ylabel='pairs per injected electron')
    ax[2].legend(fontsize=7, frameon=False)
    for x in ax:
        x.grid(alpha=0.25, lw=0.5)
    fig.tight_layout(); fig.savefig(FIG, dpi=150)


if __name__ == '__main__':
    main()
