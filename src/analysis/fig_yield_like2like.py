"""One-page comparison of the ab initio Si ionization model with measurements and other models, like to like only.

Rule: a measurement or another model sits on a panel only if it describes the same quantity, for the same device physics
(device-level vs bulk), at the same (or a quantified-negligible) temperature difference. Each panel states its match.

(a) case A, Lewis et al. 2025 VUV4 SiPM p2(E) at 163/213/233 K  vs  device-level model (same device stack, same T; N_s from data)
(b) case A, Lewis VUV4 mean yield eta(E) at 163 K (IV and waveform)  vs  the same device-level model, 163 K
(c) bulk electron injection: Bauer & Ludeke 1994 BEEM quantum yield vs electron kinetic energy  vs  bulk cascade with an injected
    electron (no first pair), 300 K; Alig et al. 1980 model of the same quantity
(d) bulk mean pair energy eps(E) = E/<n>: skipper-CCD Rodrigues 2020 (5.9 keV, 123 K) and Botti 2022 (99-150 eV, 130 K)
    vs bulk cascade at 135 K; Nielsen & Fischetti 2026 full-band MC (same quantity, bulk)
(e) bulk Fano factor: Rodrigues 2020, Botti 2022 (upper limit)  vs  bulk cascade
(f) bulk p_n(E) for a dark-matter deposit (heavy mediator): this work 135 K  vs  Ramanathan & Kurinsky 2020 p100K (bulk, 100 K)
Not compared (not like to like): photodiode eta(E) of Canfield 1998 / Korde 1987 (300 K) and WFC3 (224 K) -- different device
stacks with no device model; the bulk prediction or RK vs Lewis (device physics differs).
Usage: python src/analysis/fig_yield_like2like.py [device_tag]   (default: the first present of _abinitio_bse_qp, _abinitio_v2,
_abinitio_sharedop; the device gap +-1 sigma runs {tag}_p1 / _m1 enter the device band when present)
Output: latex/figures/Y_like2like.pdf/.png, data/si_ionization/like2like_summary.json
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [HERE, os.path.join(ROOT, 'src')]
from dmtargets.paths import expand as dmt_expand
import analyze_yield_si_device as AD

BENCH = os.path.join(ROOT, 'data', 'benchmarks'); AB = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio')
C = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300', '#6250d6', '#e34948']   # validated order (HANDOFF)
INK, MUTED, GRID = '#222222', '#6b6b6b', '#e4e4e0'
OURS = C[0]
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': MUTED,
                     'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED, 'legend.frameon': False})
DATA = json.load(open(os.path.join(BENCH, 'si_yield_data.json')))
summary = {}


def match(ax, text):
    ax.text(0.0, -0.17, text, transform=ax.transAxes, fontsize=6.5, color=MUTED, va='top', ha='left', style='italic')


def panel_device(axa, axb, tag):
    d, data = AD.load(tag); gap = AD.load_gap(tag)
    res = {k: AD.analyse(d, data, k, gap=gap) for k in d['ns']}
    best = min(res, key=lambda k: res[k]['chi2_corr']); r = res[best]
    E, T = np.array(r['E']), np.array(r['T'])
    for T0, col, mk in zip(AD.TEMPS, C[:3], 'osD'):
        s = T == T0; o = np.argsort(E[s])
        e = E[s][o]; m = np.array(r['p2_model'])[s][o]; b = np.array(r['p2_sys_band'])[s][o]
        axa.fill_between(e, m - b, m + b, color=col, alpha=0.15, lw=0)
        axa.plot(e, m, color=col, lw=1.6, label=f'device model, {T0[:-1]} K')
        axa.errorbar(e, np.array(r['p2_data'])[s][o], np.array(r['p2_err'])[s][o], fmt=mk, ms=4.2, color=col, mec=INK, mew=0.6,
                     elinewidth=0.8, capsize=1.5, label=f'Lewis 2025, {T0[:-1]} K')
    axa.set_xlabel('photon energy (eV)'); axa.set_ylabel(r'$p_2$ (two pairs per detected photon)')
    axa.set_title(f'(a) case A: device level, Lewis VUV4 SiPM\n'
                  rf'correlated $\chi^2$ = {r["chi2_corr"]:.0f}/{r["npts"]} at $N_s$ = {float(best):.0e} cm$^{{-3}}$', fontsize=8, loc='left')
    axa.legend(fontsize=6, ncol=2, loc='upper left')
    match(axa, 'Match: same SiPM stack (p+ surface, oxide, D_x), same T, same photon\n'
               'energies and bandpass. One device parameter (surface doping N_s)\n'
               'chosen by the data; band = device + model systematics.')
    eta = DATA['eta_vs_E']; s = T == '163K'; o = np.argsort(E[s])
    axb.plot(E[s][o], np.array(r['eta_model'])[s][o], color=C[0], lw=1.6, marker='o', ms=3, label='device model, 163 K')
    for lab, mk, txt in (('Lewis2025_VUV4_IV_163K', 's', 'Lewis 2025 IV, 163 K'), ('Lewis2025_VUV4_waveform_163K', 'D', 'Lewis 2025 waveform, 163 K')):
        a = np.array(eta[lab]); axb.plot(a[:, 0], a[:, 1], mk, ms=4, color='white', mec=INK, mew=0.9, label=txt)
    axb.set_xlabel('photon energy (eV)'); axb.set_ylabel(r'mean yield $\eta$ (pairs per detected photon)')
    axb.set_title('(b) case A: mean yield, same device', fontsize=8, loc='left'); axb.legend(fontsize=6, loc='upper left')
    match(axb, 'Match: same device and run (163 K); eta = 1 + p2 + 2 p3 from the\n'
               'model of (a). Not shown: Canfield/Korde (300 K) and WFC3 (224 K)\n'
               'photodiodes, whose device stacks we have not modelled.')
    summary['device'] = dict(tag=tag, best_Ns=best, chi2_corr=r['chi2_corr'], npts=r['npts'], gap_in_band=r.get('gap_in_band', False))


def panel_beem(ax):
    y = json.load(open(os.path.join(BENCH, 'yield_si_band_physics_ab_optical_sel.json')))
    E = np.array(y['beem']['E']); q = np.array(y['variants']['all_XW']['beem_qy'])
    ax.plot(E, q, color=OURS, lw=1.8, marker='o', ms=3, label='this work, bulk, 300 K')
    bl = np.array(DATA['electron_injection_qy']['BauerLudeke1994_BEEM']); al = np.array(DATA['electron_injection_qy']['Alig1980_model'])
    ax.plot(bl[:, 0], bl[:, 1], 'o', ms=3.2, color='white', mec=INK, mew=0.8, label='Bauer & Ludeke 1994 (BEEM)')
    ax.plot(al[:, 0], al[:, 1], ls='--', color=MUTED, lw=1.1, label='Alig et al. 1980 (model)')
    ax.set_xlim(1.5, 7.2); ax.set_xlabel('injected electron kinetic energy above CBM (eV)')
    ax.set_ylabel('pairs created per injected electron')
    rms = y['variants']['all_XW']['beem_rms']
    ax.set_title(f'(c) bulk, electron injection (no first pair)\nrms vs BEEM = {rms:.3f}, nothing tuned', fontsize=8, loc='left')
    ax.legend(fontsize=6, loc='upper left')
    match(ax, 'Match: same quantity (pairs per injected hot electron), bulk Si.\n'
              'Caveats: BEEM injects forward-directed electrons through NiSi2/Si(111);\n'
              'T not stated in the sources read (assumed 300 K).')
    summary['beem_rms'] = rms


def eps_load(T, tag=''):
    f = os.path.join(AB, f'eps_vs_E_{T}K{tag}.json')
    return json.load(open(f)) if os.path.exists(f) else None


# 2026-12-18: central chain of panels (d)-(f). Default: the combined central (QP bands + QP-BSE X/L/K + exchange + PAW + cascade
# extensions; doc sec. 8n) when its outputs exist, else the RPA chain. DMT_FIG_CHAIN overrides ('' = RPA).
#   eps : eps_vs_E_135K{EPS}.json (cascade, all extensions); gap band: eps_vs_E_135K_{p1,m1}{GAP}.json (the chain without
#         extensions, its own +-1 sigma rebuild), applied as a half-range around the central
#   p_n : pn_budget_135K_heavy{BUD}.{json,npz} (central = the full-band walk when pn_error_budget found it)
_COMB = dict(EPS='_bse_qp_paw_xsqwf-hi-valext-core', GAP='_bse_qp', BUD='_bse_qp_paw_xsqwf-hi-valext-core', label='combined QP central')
_RPA = dict(EPS='', GAP='', BUD='', label='RPA central')


def chain():
    if 'DMT_FIG_CHAIN' in os.environ:
        x = os.environ['DMT_FIG_CHAIN']
        return dict(EPS=x, GAP=x.split('_paw')[0].split('_x')[0], BUD=x, label=f'chain {x or "RPA"}')
    ok = all(os.path.exists(os.path.join(AB, f)) for f in (f"eps_vs_E_135K{_COMB['EPS']}.json", f"pn_budget_135K_heavy{_COMB['BUD']}.npz"))
    return _COMB if ok else _RPA


def panel_eps(ax, axf):
    ch = chain()
    c, p, m, w = eps_load(135, ch['EPS']), eps_load(135, '_p1' + ch['GAP']), eps_load(135, '_m1' + ch['GAP']), eps_load(163)
    E = np.array([r['E'] for r in c['rows']]); eps = np.array([r['eps'] for r in c['rows']])
    se = np.array([r['eps_err'] for r in c['rows']])
    bud = json.load(open(os.path.join(AB, f"pn_budget_135K_heavy{ch['BUD']}.json")))
    oth = [r for r in bud['rows'] if r['id'] != 1 and r.get('d_eps150') is not None]   # placeholders included (never shrink the band)
    s_oth = float(np.sqrt(sum(r['d_eps150'] ** 2 for r in oth)))           # non-gap items at 150 eV, applied as an E-independent shift
    import gap_lattice as GL
    lat = GL.update(135.0)                                                # ab initio lattice update of E_g (identity until it exists)
    if p and m:
        ep = np.array([r['eps'] for r in p['rows']]); em = np.array([r['eps'] for r in m['rows']])
        n_ = min(len(E), len(ep), len(em))                                # the gap runs stop at 1 keV; the central may go to 5.9 keV
        hg = np.zeros_like(E); hg[:n_] = (ep[:n_] - em[:n_]) / 2; hg[n_:] = hg[n_ - 1]
        eps = eps + lat['nsig'] * hg; sg = lat['ratio'] * np.abs(hg)
        ax.fill_between(E, eps - sg, eps + sg, color=OURS, alpha=0.18, lw=0, label=r'gap $\pm1\sigma$ (rebuilt chain)')
    else:
        sg = np.zeros_like(E)
    tot = np.sqrt(sg ** 2 + s_oth ** 2 + se ** 2)
    ax.fill_between(E, eps - tot, eps + tot, color=OURS, alpha=0.08, lw=0, label='total (gap + other budget items)')
    ax.errorbar(E, eps, se, color=OURS, lw=1.8, marker='o', ms=3, capsize=0, label=f"this work, bulk, 135 K ({ch['label']})")
    if bud.get('central_source', '').startswith('full-band'):            # the walk's eps150 next to the cascade curve
        ax.plot([150], [bud['eps150_central']], marker='*', ms=8, color=OURS, ls='none', label='full-band walk, 150 eV')
    Einf = c['eps_inf']; ax.plot([1000, 5900], [Einf, Einf], color=OURS, ls=':', lw=1.4)
    ax.annotate(f'differential (150-1000 eV)\n{Einf:.3f}, extended', (2300, Einf), (700, Einf + 0.17), fontsize=6, color=OURS,
                arrowprops=dict(arrowstyle='-', color=OURS, lw=0.6))
    sk = {s['ref'].split()[0]: s for s in DATA['skipper']}
    r_ = sk['Rodrigues']; b_ = sk['Botti']
    ax.errorbar([5900], [r_['eps_eV']], [r_['eps_err']], fmt='s', ms=5, color='white', mec=INK, mew=1, label='Rodrigues 2020, 5.9 keV, 123 K')
    ax.errorbar([np.sqrt(99.3 * 150)], [b_['eps_eV']], yerr=[b_['eps_err']], xerr=[[np.sqrt(99.3 * 150) - 99.3], [150 - np.sqrt(99.3 * 150)]],
                fmt='D', ms=4.5, color='white', mec=INK, mew=1, elinewidth=0.9, label='Botti 2022, 99-150 eV, 130 K')
    for v, lab in ((3.10, 'TDDFT loss'), (3.50, 'GW/BSE loss')):
        ax.plot([18, 28], [v, v], color=C[1], lw=1.6)
        ax.text(30, v, f'Nielsen & Fischetti 2026,\nfull-band MC, {lab}', fontsize=5.8, color=INK, va='center')
    ax.set_xscale('log'); ax.set_xlim(15, 9000); ax.set_ylim(3.0, 4.35)
    ax.set_xlabel('deposited energy E (eV)'); ax.set_ylabel(r'mean pair energy $\varepsilon = E/\langle n\rangle$ (eV)')
    ax.set_title(rf'(d) bulk mean pair energy: $\varepsilon_\infty$ = {Einf:.2f} vs measured 3.71-3.75', fontsize=8, loc='left')
    ax.legend(fontsize=6, loc='lower right')
    dT = ''
    if w:
        dT = f" 135->163 K: eps_inf {w['eps_inf'] - Einf:+.3f} eV."
    match(ax, 'Match: skipper-CCD bulk deposits (full collection) vs bulk cascade;\n'
              f'data at 123-130 K, model at 135 K.{dT}\n'
              'Above 50 eV the first-pair kind (X-ray, Compton, DM) does not matter.')
    F = np.array([r['fano'] for r in c['rows']]); n = np.array([r['events'] for r in c['rows']])
    sF = F * np.sqrt(2.0 / (n - 1))                                       # Gaussian approximation of the variance error
    # 2026-12-18: systematic band = gap chain (lattice-updated) (+) budget items' d_F150 (E-independent, placeholders included)
    othF = [r for r in bud['rows'] if r['id'] != 1 and r.get('d_F150') is not None]
    s_othF = float(np.sqrt(sum(r['d_F150'] ** 2 for r in othF)))
    sgF = np.zeros_like(E)
    if p and m:
        Fp = np.array([r['fano'] for r in p['rows']]); Fm = np.array([r['fano'] for r in m['rows']])
        n_ = min(len(E), len(Fp), len(Fm)); hF = np.zeros_like(E); hF[:n_] = (Fp[:n_] - Fm[:n_]) / 2; hF[n_:] = hF[n_ - 1]
        F = F + lat['nsig'] * hF; sgF = lat['ratio'] * np.abs(hF)
        axf.fill_between(E, F - sgF, F + sgF, color=OURS, alpha=0.18, lw=0, label=r'gap $\pm1\sigma$ (rebuilt chain)')
    totF = np.sqrt(sgF ** 2 + s_othF ** 2 + sF ** 2)
    if othF:
        axf.fill_between(E, F - totF, F + totF, color=OURS, alpha=0.08, lw=0, label='total (gap + other budget items)')
    axf.errorbar(E, F, sF, color=OURS, lw=1.6, marker='o', ms=3, capsize=0, label='this work, bulk, 135 K')
    axf.errorbar([5900], [r_['fano']], [r_['fano_err']], fmt='s', ms=5, color='white', mec=INK, mew=1, label='Rodrigues 2020, 5.9 keV')
    axf.errorbar([np.sqrt(99.3 * 150)], [b_['fano_upper_90']], yerr=[[0.03], [0]], uplims=[True], fmt='_', ms=8, color=INK,
                 label='Botti 2022, 90% CL upper limit')
    hiE = E >= 250; Fw = float(np.average(F[hiE], weights=1 / sF[hiE] ** 2)); Fe = float(1 / np.sqrt(np.sum(1 / sF[hiE] ** 2)))
    axf.plot([250, 5900], [Fw, Fw], color=OURS, ls=':', lw=1.2)
    axf.set_xscale('log'); axf.set_xlim(15, 9000); axf.set_ylim(0.0, 0.34)
    axf.set_xlabel('deposited energy E (eV)'); axf.set_ylabel(r'Fano factor $F = \mathrm{var}(n)/\langle n\rangle$')
    axf.set_title(f'(e) bulk Fano factor: {Fw:.3f} $\\pm$ {Fe:.3f} (stat, E $\\geq$ 250 eV) vs 0.119', fontsize=8, loc='left')
    axf.legend(fontsize=6, loc='center right')
    match(axf, 'Match: same detectors and bulk deposits as (d). Band: gap chain (+)\n'
               + ('every budget item at 150 eV (E-independent).' if othF else 'no other budget items yet (old budget file).'))
    summary['eps'] = dict(chain=ch, eps150_walk=(bud.get('eps150_central') if bud.get('central_source', '').startswith('full-band') else None), eps150_cascade=bud.get('eps150_cascade', bud.get('eps150_central')), eps_inf=Einf, eps_inf_stat=c['eps_inf_err'], gap_band_150=float(sg[E == 150][0]), other_items_150=s_oth,
                          eps_inf_163K=(w['eps_inf'] if w else None), fano_hiE=Fw, fano_hiE_stat=Fe,
                          fano_gap_band_hiE=float(np.mean(sgF[hiE])), fano_other_items=s_othF, lattice=lat)


def panel_dm(ax):
    z = np.load(os.path.join(AB, f"pn_budget_135K_heavy{chain()['BUD']}.npz"))
    E, P, st, dl = z['E'], z['P'], z['stat'], z['deltas']
    band = np.sqrt(st ** 2 + np.sum(dl ** 2, axis=0))
    rk = np.loadtxt(dmt_expand('~/work/ccd_build/src/data/p100K_table.csv'), delimiter=',')
    lines = []
    for j, col in zip(range(4), (C[0], C[7], C[2], C[6])):
        ax.fill_between(E, np.clip(P[:, j] - band[:, j], 0, 1), np.clip(P[:, j] + band[:, j], 0, 1), color=col, alpha=0.15, lw=0)
        l, = ax.plot(E, P[:, j], color=col, lw=1.7); lines.append(l)
        ax.plot(rk[:, 0], rk[:, j + 1] / np.maximum(rk[:, 1:].sum(1), 1e-12), color=col, lw=1.0, ls='--')
        k = np.argmin(abs(E - 3.0)) if j == 0 else np.argmax(P[:, j]); ax.text(E[k], min(P[k, j] + 0.04, 1.03), f'$p_{j + 1}$', color=INK, fontsize=7, ha='center')
    ax.plot([], [], color=MUTED, lw=1.7, label='this work, 135 K (band: full budget)')
    ax.plot([], [], color=MUTED, lw=1.0, ls='--', label='Ramanathan & Kurinsky 2020, p100K')
    ax.set_xlim(1, 16); ax.set_ylim(0, 1.08); ax.set_xlabel('deposited energy E (eV)'); ax.set_ylabel(r'$p_n(E)$')
    ax.set_title('(f) bulk dark-matter deposit (heavy mediator): $p_n(E)$', fontsize=8, loc='left')
    ax.legend(fontsize=6, loc='upper right')
    match(ax, 'Match: both are bulk pair-number models for an energy deposit E.\n'
              'RK is at 100 K: the ab initio gap differs by 1.6 meV from 135 K, below\n'
              'the width of any structure here. RK has no DM-specific first pair.')


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else next(t for t in ('_abinitio_bse_qp', '_abinitio_v2', '_abinitio_sharedop')
                                                     if os.path.exists(os.path.join(BENCH, f'yield_si_device{t}.json')))
    fig, ax = plt.subplots(2, 3, figsize=(13.2, 9.4))
    for a in ax.flat:
        a.grid(color=GRID, lw=0.5); a.tick_params(labelsize=7)
    panel_device(ax[0, 0], ax[0, 1], tag)
    panel_beem(ax[0, 2])
    panel_eps(ax[1, 0], ax[1, 1])
    panel_dm(ax[1, 2])
    fig.suptitle('Si ionization yield: ab initio model vs measurements and other models, compared only like to like\n'
                 '(device vs device, bulk vs bulk, matched temperature and quantity)', fontsize=10.5, x=0.01, ha='left', y=0.985)
    fig.subplots_adjust(left=0.055, right=0.99, top=0.885, bottom=0.12, wspace=0.27, hspace=0.62)
    out = os.path.join(ROOT, 'latex', 'figures', 'Y_like2like')
    fig.savefig(out + '.pdf'); fig.savefig(out + '.png', dpi=170)
    json.dump(summary, open(os.path.join(ROOT, 'data', 'si_ionization', 'like2like_summary.json'), 'w'), indent=1)
    print(json.dumps(summary, indent=1)); print('wrote', out + '.png')


if __name__ == '__main__':
    main()
