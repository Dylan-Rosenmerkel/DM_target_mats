"""H0-H4 back-contact charge-collection models (dmtargets.cce_models) on ONE measured doping profile, compared with the user's Fe-55
collection points (10/50/90 % at 1.7/3.1/4.0 um from the OUTER back surface). Outputs:
  data/pcc/cce_models.json : z' grid (below the poly/Si interface), CCE(z') per model, crossings (z' and outer), rms vs the Fe-55
                             points, onset values, 210Pb point-deposit feed per bin
  latex/figures/cce_models_outer_origin.png : the profiles vs depth from the outer surface (dead stack shaded), the Fe-55 points,
                             a Gumbel through them for reference, and the doping
(latex/figures/explainer_cce_models.png belongs to fig_explainer.py, the explainer note's figure with the DAMIC-M study curves;
until 2026-12-14 this script wrote that file too and overwrote it.)

Setup (2026-12-14, after the user's corrections: the ~3e20 SIMS plateau is the ~1 um poly, an ohmic contact for the front-side
substrate voltage; the Fe-55 depths count from the outer surface):
- doping: the digitized back-side SIMS in the Si (cce_models.sims_doping_table, interface at D_STACK_UM = 1.45 um) with the tail
  e-folding lam2 of the H4 calibration (data/pcc/cce_h4_manybody.json, src/analysis/pcc_h4_calibrate.py; run that first);
- poly: ohmic contact, S = s_ohmic(135 K) (thermionic hole velocity, 2.2e6 cm/s);
- Auger: the standard C = 2.8e-31 cm^6/s for every model (no per-model fit), plus H4 at its calibrated C_eff ('H4cal');
- 210Pb surface source exp(-z'/3 um) from the poly/Si interface (the convention of all PCC scripts; from the outer surface: x 0.62).
No per-model fitting: the question is which statistics + band-gap model reproduce the Fe-55 points on the measured profile at all.
(H2/H3, Boltzmann + Slotboom / del Alamo, cannot: even with C free they miss by rms 0.47/0.49 um, research/pcc_firstprinciples.)
History: until 2026-12-14 H2 was fitted (lam1, lam2 of the analytic profile, plus a plateau depth inside the Si) to the Fe-55 points
applied from the poly/Si interface, with S = 1e5 cm/s.
The 210Pb TRACK feeds and limits come from pcc_track_mc.py / pcc_track_scans.py with PROFILE_SET=cce (queue 40).
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
from dmtargets.cce_models import D_STACK_UM, FE55_OUTER_UM, cce, crossings, s_ohmic, sims_doping_table   # noqa: E402
from dmtargets.pcc_background import gumbel_profile, pcc_ne_spectrum_profile   # noqa: E402

z = np.linspace(0, 8, 1601); T = 135.0; S = s_ohmic(T); C_STD = 2.8e-31
cal = json.load(open(os.path.join(R, 'data', 'pcc', 'cce_h4_manybody.json')))['calibration']
tab = sims_doping_table(cal['lam2'], z_grid=z)
MODELS = {'H0': ('H0', C_STD, 'H0: diffusion only'), 'H1': ('H1', C_STD, 'H1: ideal built-in field'),
          'H2': ('H2', C_STD, 'H2: Boltzmann + Slotboom BGN'), 'H3': ('H3', C_STD, 'H3: Boltzmann + del Alamo BGN'),
          'H4': ('H4', C_STD, r'H4: Fermi-Dirac + many-body BGN'),
          'H4cal': ('H4', cal['C_auger_eff'], r'H4, Auger $C_{\rm eff}$ fitted to Fe-55')}
prof = {k: cce(m, z, S_cm_s=S, T=T, C_auger=C, table=tab) for k, (m, C, _) in MODELS.items()}
PB = 56e-9 * 86400 * 38.0 / (2.33 * 38.0 * 0.0675 / 1000.0) * 365.25
src = [dict(kind='surface', rate_per_kg_year=PB, lambda_um=3.0, E_lo_eV=1000.0, E_hi_eV=60000.0)]
tgt = np.array(FE55_OUTER_UM)
out = dict(setup=dict(lam2=cal['lam2'], d_stack_um=D_STACK_UM, S_cm_s=S, T_K=T, C_auger=C_STD, C_auger_H4cal=cal['C_auger_eff'],
                      targets_outer_um=list(FE55_OUTER_UM), profile='digitized back-side SIMS in the Si + exp tail lam2 (H4 calibration)',
                      pb210_source="surface, exp(-z'/3 um) from the poly/Si interface"),
           z_um=z.tolist(), cce={k: p.tolist() for k, p in prof.items()}, crossings={}, crossings_outer={}, rms_vs_fe55_um={}, onset={},
           points_feed={})
for k, p in prof.items():
    c = np.array(crossings(z, p)); co = c + D_STACK_UM
    out['crossings'][k] = c.tolist(); out['crossings_outer'][k] = co.tolist()
    out['rms_vs_fe55_um'][k] = float(np.sqrt(np.mean((co - tgt) ** 2))) if np.all(np.isfinite(co)) else float('nan')
    out['onset'][k] = {f'{q:g}': float(np.interp(q, z, p)) for q in (0.0, 0.25, 0.5, 1.0, 1.5)}
    pm = np.maximum.accumulate(p) + 1e-12 * np.arange(len(p))
    feed = pcc_ne_spectrum_profile(src, lambda e, _p=pm: np.interp(e, _p, z), kmax=30, nE=60)['total']
    out['points_feed'][k] = np.asarray(feed).tolist()
    print(f'{k}: 10/50/90 % at ' + '/'.join(f'{v:.2f}' for v in co) + f' um from the outer surface (rms {out["rms_vs_fe55_um"][k]:.2f});'
          ' eta(Si depth 0, 0.5, 1 um) = ' + ', '.join(f"{out['onset'][k][q]:.1e}" for q in ('0', '0.5', '1')) +
          f'; 210Pb points k 1-5: {np.sum(feed[1:6]):.3g}', flush=True)
json.dump(out, open(os.path.join(R, 'data', 'pcc', 'cce_models.json'), 'w'), indent=1)

zo = z + D_STACK_UM
g = gumbel_profile(*FE55_OUTER_UM); xo = np.linspace(0, 8, 1601)
eg = np.where(xo < D_STACK_UM, 0.0, 1 - np.exp(-np.exp((xo - g['mu']) / g['beta'])))
COL = {'H0': '#666666', 'H1': '#257de0', 'H2': '#f47230', 'H3': '#00b894', 'H4': '#8e44ad', 'H4cal': '#8e44ad'}
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
fig, ax = plt.subplots(1, 3, figsize=(7.6, 3.5), gridspec_kw=dict(width_ratios=[1, 1, 0.8]))
for a, lg in zip(ax[:2], (False, True)):
    a.axvspan(0, D_STACK_UM, color='#e9e6df', lw=0)
    a.plot(xo, eg, color='k', ls=':', lw=1.2, label='Gumbel through the Fe-55 points')
    for k, (_, _, lab) in MODELS.items():
        a.plot(zo, prof[k], color=COL[k], lw=1.6, ls='--' if k == 'H4' else '-',
               label=lab + (r' ($C=2.8\times10^{-31}$)' if k == 'H4' else ''))
    a.plot(tgt, [0.1, 0.5, 0.9], 'o', color='k', ms=4, zorder=5, label='Fe-55 points (user)')
    a.set_xlabel(r'depth from the outer back surface ($\mu$m)'); a.grid(color='#e4e4e0', lw=0.5)
    if lg:
        a.set_yscale('log'); a.set_ylim(1e-6, 1.2); a.set_xlim(0, 4.5); a.set_title('onset (log scale)', fontsize=8, loc='left')
    else:
        a.set_xlim(0, 7); a.text(0.72, 0.55, 'poly +\noxides\n(dead)', ha='center', fontsize=6.5, color='#555555')
ax[0].set_ylabel(r'CCE $=P$(hole reaches bulk)')
fig.legend(*ax[0].get_legend_handles_labels(), loc='lower center', ncol=3, fontsize=6.5)
zs = np.linspace(0, 6, 400)
ax[2].axvspan(0, D_STACK_UM, color='#e9e6df', lw=0)
ax[2].semilogy(zs + D_STACK_UM, np.interp(zs, tab[0], tab[1]), color='k', lw=1.5)
ax[2].set_xlabel(r'depth from outer surface ($\mu$m)'); ax[2].set_ylabel(r'P in the Si (cm$^{-3}$)')
ax[2].set_xlim(0, 7); ax[2].set_ylim(1e14, 1e21); ax[2].grid(color='#e4e4e0', lw=0.5); ax[2].set_title('SIMS + tail', fontsize=8, loc='left')
fig.tight_layout(rect=(0, 0.17, 1, 1)); fig.savefig(os.path.join(R, 'latex', 'figures', 'cce_models_outer_origin.png'), dpi=200); plt.close(fig)
