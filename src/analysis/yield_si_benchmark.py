"""Near-threshold yield benchmark for Si (plan step 1, docs/theory/yield_model_next.md): the default cascade (CascadeELF, effective-mass
carriers, D = 7.65e8 eV/cm fitted to five high-energy pair energies) and CCDarkSens' p100K table (the Ramanathan-Kurinsky model)
against measured data (data/benchmarks/si_yield_data.json, from src/analysis/si_yield_data.py):
  * p1, p2 and eta = <n> at 3.3-7.75 eV (Lewis et al. 2025, 163-233 K): the region light DM probes;
  * eta vs E from Canfield (300 K), Korde (300 K), WFC3 (224 K);
  * pair energy and Fano factor at 99-150 eV (Botti, 130 K) and at 5.9 keV (Rodrigues, 123 K; the cascade's mean pair energy is
    flat above ~50 eV, so its 150 eV value stands in).
Caveat: photons create the first pair by a vertical (k-conserving) optical transition, while the cascade shares E - E_g by the joint
DOS; a DM deposit is not vertical either (it transfers momentum), so the photon data test the cascade's later steps more cleanly than
its first one. Writes data/benchmarks/yield_si_benchmark.json and latex/figures/yield_si_benchmark.png.
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.dirname(__file__)]
from dmtargets.material_response import MaterialResponse   # noqa: E402
from dmtargets.ionization import CascadeELF                # noqa: E402
from yield_fit_v2 import load                              # noqa: E402

PKG = dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
P100K = dmt_expand('~/work/ccd_build/src/data/p100K_table.csv')
D_DEFAULT, EG, HW, RHO = 7.65e8, 1.16, 0.063, 2.329          # spec default D; Si gap at ~100-160 K; optical phonon; density
N = int(os.environ.get('N_EVENTS', 20000))


II = os.path.join(ROOT, 'data', 'benchmarks', 'ii_si.json')


def ii_factor():
    """Momentum-conserving suppression of the ionization rate from the Si bands (src/analysis/ii_si.py), or None."""
    if not os.path.exists(II):
        return None
    j = json.load(open(II))
    return {0: (np.array(j['E_eV']), np.array(j['f_e'])), 1: (np.array(j['E_eV']), np.array(j['f_h']))}


def cascade(D=D_DEFAULT, seed=3, kc=False):
    d = load('Si')
    return CascadeELF(MaterialResponse.load(PKG), d['Ev'], d['gv'], d['Ec'], d['gc'], EG, HW, D, d['V'], RHO, seed=seed,
                      effective_mass=True, ii_factor=ii_factor() if kc else None)


def stats(n):
    n = np.asarray(n)
    return dict(p1=float((n == 1).mean()), p2=float((n == 2).mean()), p3=float((n >= 3).mean()), eta=float(n.mean()),
                fano=float(n.var() / max(n.mean(), 1e-12)))


def p100k_at(E):
    T = np.loadtxt(P100K, delimiter=',')
    P = np.array([np.interp(E, T[:, 0], T[:, j]) for j in range(1, T.shape[1])])
    P = P / max(P.sum(), 1e-12)
    n = np.arange(1, len(P) + 1)
    return dict(p1=float(P[0]), p2=float(P[1]), p3=float(P[2:].sum()), eta=float((n * P).sum()))


def main():
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))
    models = {'cascade': cascade()}
    if ii_factor() is not None:
        models['cascade_kc'] = cascade(kc=True)                # + momentum-conserving threshold (plan step 2)
    lew = data['lewis2025_pn']
    Es = sorted({r['E_eV'] for rows in lew.values() for r in rows})
    Egrid = np.round(np.arange(1.5, 10.01, 0.25), 3)
    res = dict(settings=dict(D_eV_cm=D_DEFAULT, Eg_eV=EG, hw_ph_eV=HW, n_events=N, model='CascadeELF effective_mass',
                             models=list(models)), p100K={}, curve=dict(E_eV=Egrid.tolist(), p100K_eta=[], p100K_p2=[]))
    for name, mc in models.items():
        res[name] = {f'{E:g}': stats(mc.pairs(E, N)) for E in Es}
        res['curve'][f'{name}_eta'], res['curve'][f'{name}_p2'] = [], []
        for E in Egrid:
            st = stats(mc.pairs(E, N // 4))
            res['curve'][f'{name}_eta'].append(st['eta']); res['curve'][f'{name}_p2'].append(st['p2'])
    for E in Es:
        res['p100K'][f'{E:g}'] = p100k_at(E)
    for E in Egrid:
        q = p100k_at(E)
        res['curve']['p100K_eta'].append(q['eta']); res['curve']['p100K_p2'].append(q['p2'])
    # agreement with Lewis (mean over 163/213/233 K at each energy; spread = temperature/systematic spread)
    cmp = {}
    for E in Es:
        rows = [r for rows in lew.values() for r in rows if r['E_eV'] == E]
        p2 = np.array([r['p2'] for r in rows]); eta = np.array([r['eta'] for r in rows])
        cmp[f'{E:g}'] = dict(lewis_p2_mean=float(p2.mean()), lewis_p2_spread=float(p2.max() - p2.min()),
                             lewis_eta_mean=float(eta.mean()), p100K_p2=res['p100K'][f'{E:g}']['p2'], p100K_eta=res['p100K'][f'{E:g}']['eta'])
        for name in models:
            cmp[f'{E:g}'][f'{name}_p2'] = res[name][f'{E:g}']['p2']; cmp[f'{E:g}'][f'{name}_eta'] = res[name][f'{E:g}']['eta']
    res['vs_lewis'] = cmp
    sel = [c for E, c in cmp.items() if float(E) > 4.5]            # energies where a second pair is possible
    for who in list(models) + ['p100K']:
        res[f'{who}_rms_p2_vs_lewis'] = float(np.sqrt(np.mean([(c[f'{who}_p2'] - c['lewis_p2_mean']) ** 2 for c in sel])))
        res[f'{who}_rms_eta_vs_lewis'] = float(np.sqrt(np.mean([(c[f'{who}_eta'] - c['lewis_eta_mean']) ** 2 for c in sel])))
    # pair energy / Fano where the cascade is flat (Skipper data)
    res['high_E'] = {}
    for name, mc in models.items():
        st = stats(mc.pairs(150.0, N // 4))
        res['high_E'][name] = dict(E_eV=150.0, eps_eV=150.0 / st['eta'], fano=st['fano'])
    res['high_E']['measured'] = dict(Botti_eps=3.71, Botti_eps_err=0.08, Botti_fano_ul=0.31, Rodrigues_eps=3.749, Rodrigues_fano=0.119)
    json.dump(res, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_si_benchmark.json'), 'w'), indent=1)
    plot(res, data)
    print(json.dumps({k: v for k, v in res.items() if k not in ('curve', 'cascade', 'cascade_kc', 'p100K')}, indent=1))


def plot(res, data):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    BLUE, ORANGE, GREEN, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#1baf7a', '#222222', '#6b6b6b', '#e4e4e0'
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.2))
    c = res['curve']
    a1.plot(c['E_eV'], c['cascade_p2'], color=GREEN, lw=1.8, label='cascade (ours, default)')
    if 'cascade_kc_p2' in c:
        a1.plot(c['E_eV'], c['cascade_kc_p2'], color=GREEN, lw=1.4, ls=':', label='cascade + momentum-conserving threshold')
    a1.plot(c['E_eV'], c['p100K_p2'], color=INK, lw=1.0, ls='--', label='p100K (R-K model)')
    for (T, rows), mk in zip(sorted(data['lewis2025_pn'].items()), ('o', 's', '^')):
        a1.plot([r['E_eV'] for r in rows], [r['p2'] for r in rows], mk, color=BLUE, ms=4, mfc='none' if T != '163K' else BLUE,
                label=f'Lewis 2025, {T}')
    a1.set_xlim(3, 8.2); a1.set_ylim(0, 1); a1.set_xlabel('photon / deposited energy (eV)'); a1.set_ylabel('$p_2$ = P(2 pairs)')
    a1.set_title('(a) second pair', fontsize=8, loc='left')
    a2.plot(c['E_eV'], c['cascade_eta'], color=GREEN, lw=1.8, label='cascade (ours)')
    if 'cascade_kc_eta' in c:
        a2.plot(c['E_eV'], c['cascade_kc_eta'], color=GREEN, lw=1.4, ls=':', label='cascade + momentum conservation')
    a2.plot(c['E_eV'], c['p100K_eta'], color=INK, lw=1.0, ls='--', label='p100K (R-K model)')
    styles = {'Lewis2025_VUV4_IV_163K': ('x', BLUE), 'Lewis2025_VUV4_waveform_163K': ('o', BLUE), 'Canfield1998_300K': ('+', ORANGE),
              'Korde1987_300K': ('v', ORANGE), 'WFC3_Borders2010_224K': ('d', MUTED)}
    for k, (mk, col) in styles.items():
        v = np.array(data['eta_vs_E'].get(k, []))
        if len(v):
            a2.plot(v[:, 0], v[:, 1], mk, color=col, ms=4, label=k.replace('_', ' '))
    a2.set_xlim(3, 8.2); a2.set_ylim(0.9, 2.7); a2.set_xlabel('photon / deposited energy (eV)'); a2.set_ylabel(r'quantum yield $\eta = \langle n\rangle$')
    a2.set_title('(b) mean pairs', fontsize=8, loc='left')
    for ax in (a1, a2):
        ax.grid(color=GRID, lw=0.5); ax.tick_params(labelsize=7); ax.legend(fontsize=5.5, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'yield_si_benchmark.png'), dpi=160)


if __name__ == '__main__':
    main()
