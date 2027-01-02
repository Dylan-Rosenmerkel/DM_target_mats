"""Dec 18 (opt-in investigation): summary of the non-parabolic-band investigation (np_inv_*).
Reads results/np_inv_fold_np_inv_{decomp,consist,extra}.json and the curves; computes the Fermi-level bookkeeping check
(eta of the default statistics + the bgn-referenced d_eta0 vs eta of the statistics with the real valley DOS);
-> results/np_inv_summary.json, figures/np_inv_summary.png"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(TOP, 'auger'), os.path.expanduser('~/work/paper_style')]
import np_inv_lib as L  # noqa: E402
import predict_cce as pc  # noqa: E402  (installs the default calculated donor statistics)

cm = pc.cm
RES = L.RES; FIG = os.path.join(TOP, 'figures')
T = 135.0; kT = L.KB * T
F = {s: json.load(open(os.path.join(RES, f'np_inv_fold_np_inv_{s}.json')))['phys'] for s in ('decomp', 'consist', 'extra', 'corr')}
allv = {}
for s in ('decomp', 'consist', 'extra', 'corr'):
    for k, v in F[s].items():
        allv.setdefault(k, {kk: v[kk] for kk in ('chi2', 'chi2_det', 'z10_50_90_um', 'bands', 'nuis')})

# ---- Fermi-level bookkeeping at 135 K
ln, d0, P = L.parts('135')
base, npj = L.load_rows('135')
deta_bgn = np.array([r['d_eta0'] for r in npj]) - npj[0]['d_eta0']
ns = 10 ** ln
eta_def, _ = cm.fermi_eta(ns, T)
restore = L.install_stats(cm)
eta_np, _ = cm.fermi_eta(ns, T)
restore()
eta_np = eta_np - (eta_np[0] - eta_def[0])               # same low-density reference (constants drop out of the field)
gap = np.array([r['np']['dEg'] - r['par']['dEg'] for r in npj]); gap = gap - gap[0]
dlnp0 = dict(p0_equivalent=P['full'] / kT, gap_part=gap / kT, fermi_part_bgn=-deta_bgn, fermi_part_consistent=-(eta_np - eta_def),
             consistent=gap / kT - (eta_np - eta_def))
import np_inv_extra as X  # noqa: E402
for key, model in (('corr_par_1050C', 'par'), ('corr_np_1050C', 'np')):
    lc, dc = X.corr_delta('Tf1050C', model)
    dlnp0[key] = np.interp(ln, lc, dc) / kT
dlnp0['consistent_plus_corr'] = dlnp0['consistent'] + dlnp0['corr_np_1050C']
corr_rows = json.load(open(os.path.join(RES, 'np_inv_bgn_corr.json')))['rows']
corr_tab = [dict(n=r['n_cm3'], S_at_ks_1050C=r['Tf_info']['1050C']['S_at_ks'],
                 d_dEg_meV_par={k: 1e3 * (r['par'][k]['dEg'] - r['par']['S1']['dEg']) for k in ('Tf1050C', 'Tf800C')},
                 d_dEg_meV_np={k: 1e3 * (r['np'][k]['dEg'] - r['np']['S1']['dEg']) for k in ('Tf1050C', 'Tf800C')},
                 d_parts_meV_par_1050C={k: 1e3 * (r['par']['Tf1050C'][k] - r['par']['S1'][k]) for k in ('mu_ei', 'h_ion')})
            for r in corr_rows]
sel = [int(np.argmin(abs(ln - np.log10(x)))) for x in (1e19, 3e19, 1e20, 3e20)]
book = [dict(n=float(ns[i]), eta_default=float(eta_def[i]), d_eta_bgn_referenced=float(deta_bgn[i]),
             d_eta_consistent=float(eta_np[i] - eta_def[i]), dlnp0_p0_equivalent=float(dlnp0['p0_equivalent'][i]),
             dlnp0_consistent=float(dlnp0['consistent'][i])) for i in sel]

summary = dict(doc=__doc__, T=T, variants=allv, fermi_bookkeeping=book, correlated_donors_135K=corr_tab,
               dlnp0_vs_n=dict(n=ns.tolist(), **{k: v.tolist() for k, v in dlnp0.items()}),
               flex_from_spectrum=json.load(open(os.path.join(HERE, 'results', 'chi2_diag_nonpar.json')))['flex_cce'])
json.dump(summary, open(os.path.join(RES, 'np_inv_summary.json'), 'w'), indent=1)
for b in book:
    print({k: round(v, 3) if k != 'n' else f'{v:.1e}' for k, v in b.items()})

# ---- figure
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import paperstyle as PS
PS.apply()
fig, ax = plt.subplots(2, 2, figsize=(PS.FULL, 5.4))
a = ax[0, 0]
for k, c, ls, lab in (('p0_equivalent', PS.VERM, '--', 'non-parabolic, as folded before'),
                      ('consistent', PS.BLUE, '-.', 'non-parabolic, consistent everywhere'),
                      ('corr_par_1050C', PS.GREY, ':', 'correlated donors (parabolic)'),
                      ('consistent_plus_corr', PS.K, '-', 'non-parabolic consistent + correlated donors')):
    a.plot(ns, dlnp0[k], color=c, ls=ls, label=lab)
a.axhline(0, color=PS.LGREY, lw=0.5)
a.set_xscale('log'); a.set_xlim(1e18, 4e20); a.set_ylim(-1.6, 2.2); PS.nominor(a, 'x')
a.set_xlabel(r'free-electron density $n$ (cm$^{-3}$)'); a.set_ylabel(r'change of $\ln p_0$ from the default (135 K)')
a.legend(loc='upper left')
PS.panel(a, 'a')

a = ax[0, 1]
C1 = np.load(os.path.join(HERE, 'curves_np_inv_corr.npz')); nm = [str(x) for x in C1['names']]
z = C1['z_um']
for k, c, ls, lab in (('this work', PS.GREY, '-', 'parabolic (default)'), ('all consistent', PS.BLUE, '-.', 'non-parabolic, consistent everywhere'),
                      ('all consistent + correlated donors (1050C)', PS.K, '-', '+ correlated donors')):
    a.plot(z, C1['phi'][nm.index(k)], color=c, ls=ls, label=lab)
fx = summary['flex_from_spectrum']
a.plot(fx['knots_um'], fx['phi'], 'o', color=PS.VERM, mfc='w', label='free curve fitted to the spectrum')
a.set_xlim(0, 2.6); a.set_ylim(0, 1.02)
a.set_xlabel(r'depth below the poly/Si interface ($\mu$m)'); a.set_ylabel('collection probability')
a.legend(loc='lower right')
PS.panel(a, 'b')

a = ax[1, 0]
rows = [('gap part only', 'gap part only'), ('Fermi-level part only', 'Fermi-level part'),
        ('statistics only (eta, n, ionization)', 'Fermi level, consistent'),
        ('full change below n = 1e20', r'change where $n<10^{20}$'), ('full change above n = 1e20', r'change where $n>10^{20}$'),
        ('mobility only (np screening)', 'hole mobility (screening)'), ('Auger only (np screening)', 'Auger (screening)'),
        ('non-parabolic, full (p0-equivalent)', 'full, as folded before'), ('p0 + mobility + Auger (all consistent)', 'full, consistent'),
        ('parabolic + correlated donors (1050C)', 'correlated donors only'), ('all consistent + correlated donors (1050C)', 'consistent + correlated donors')]
z0 = allv['this work']['z10_50_90_um'][1]
y = np.arange(len(rows))[::-1]
dz = [allv[k]['z10_50_90_um'][1] - z0 for k, _ in rows]
a.barh(y, dz, color=[PS.LGREY] * 7 + [PS.VERM, PS.BLUE, PS.GREY, PS.K], height=0.6)
for yi, d, (k, lab) in zip(y, dz, rows):
    a.text(min(d, 0) - 0.006, yi, lab, ha='right', va='center', fontsize=6.5)
    a.text(max(d, 0) + 0.005, yi, rf'$\chi^2$ {allv[k]["chi2"]:.0f}', ha='left', va='center', fontsize=6.5)
a.axvline(0, color=PS.K, lw=0.5)
a.set_yticks([]); a.set_xlim(-0.48, 0.31); a.set_xticks([-0.2, -0.1, 0, 0.1, 0.2])
a.set_xlabel(r'shift of the 50 % depth ($\mu$m); default $\chi^2$ ' + f'{allv["this work"]["chi2"]:.0f}')
PS.panel(a, 'c')

a = ax[1, 1]
bands = list(allv['this work']['bands'])
x = np.arange(len(bands))
for i, (k, c, lab) in enumerate((('this work', PS.GREY, 'parabolic (default)'), ('p0 + mobility + Auger (all consistent)', PS.BLUE, 'non-parabolic, consistent'),
                                 ('all consistent + correlated donors (1050C)', PS.K, '+ correlated donors'))):
    a.bar(x + (i - 1) * 0.26, [allv[k]['bands'][b]['chi2'] for b in bands], width=0.26, color=c, label=lab)
a.plot(x, [allv['this work']['bands'][b]['nbins'] for b in bands], '_', color=PS.VERM, ms=12, mew=1.0, label='number of bins')
a.set_xticks(x); a.set_xticklabels([b.replace('-', ' to ') for b in bands], fontsize=6.5); PS.nominor(a, 'x')
a.set_xlabel('energy band of the back spectrum (keV)'); a.set_ylabel(r'$\chi^2$ in the band')
a.legend(loc='upper right')
PS.panel(a, 'd')
fig.tight_layout(w_pad=1.5, h_pad=1.2)
os.makedirs(FIG, exist_ok=True)
fig.savefig(os.path.join(FIG, 'np_inv_summary.png'), dpi=300)
print('wrote', os.path.join(FIG, 'np_inv_summary.png'))
