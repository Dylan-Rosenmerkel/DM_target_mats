"""Figures for latex/diffusion_pcc_pb210_explainer.tex (2026-11-26).
  explainer_diffusion.png : sigma_xy(z) (CCDarkSens default vs measured), single-pixel acceptance (default / measured / back side)
  explainer_pcc_profiles.png : collection profiles eta(z') (round-1 5 um ramp, linear 3.1 um, physics profile, + floors, thin-backside)
  explainer_pb210_feed.png : 210Pb feed per electron bin, points vs straight tracks vs scattering tracks (physics profile and linear)
  explainer_limits.png : Si limits (1-5 e- projection): our model without PCC, + 210Pb points, + 210Pb tracks (scattering MC), + 3 % floor
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
from dmtargets.pcc_background import gumbel_profile   # noqa: E402
from dmtargets.cce_models import FE55_SI_UM   # noqa: E402  (Fe-55 points from the outer surface -> z' below the poly/Si interface)
FIG = os.path.join(R, 'latex', 'figures'); INT = os.path.join(R, 'data', 'benchmarks', 'integration')
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, INK, INK2, GRID = '#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#191919', '#666666', '#e4e4e0'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
                     'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2})
PIX = 15.0

# 1. diffusion
z = np.linspace(0, 669, 400)
sig = lambda A, b: np.sqrt(-A * np.log(1 - b * z)) / PIX
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
ax[0].plot(z, sig(803.25, 6.5e-4), color=INK2, ls='--', lw=1.6, label='CCDarkSens default')
ax[0].plot(z, sig(185.0, 1.40e-3), color=BLUE, lw=2, label='measured (Fe-55, muons)')
ax[0].set_xlabel(r'depth of the interaction $z$ ($\mu$m from the pixels)'); ax[0].set_ylabel(r'cloud width $\sigma_{xy}$ (pixels)')
ax[0].legend(fontsize=8, loc='upper left'); ax[0].grid(color=GRID, lw=0.5)
ne = np.arange(1, 6); w = 0.27
acc = {'CCDarkSens default': [0.986, 0.330, 0.155, 0.090, 0.062], 'measured diffusion': [0.986, 0.397, 0.218, 0.143, 0.106],
       'back-side events (PCC)': [0.986, 0.180, 0.038, 0.009, 0.002]}
for i, (lab, c) in enumerate(zip(acc, (INK2, BLUE, ORANGE))):
    ax[1].bar(ne + (i - 1) * w, acc[lab], w * 0.9, color=c, label=lab)
ax[1].set_yscale('log'); ax[1].set_ylim(1e-3, 1.5); ax[1].set_xlabel(r'electrons in the event $n_e$'); ax[1].set_ylabel('single-pixel acceptance')
ax[1].legend(fontsize=7.5, loc='lower left'); ax[1].grid(color=GRID, lw=0.5, axis='y')
fig.tight_layout(); fig.savefig(os.path.join(FIG, 'explainer_diffusion.png'), dpi=200); plt.close(fig)

# 2. PCC profiles
g = gumbel_profile(*FE55_SI_UM)
zp = np.linspace(0, 8, 600)
eg = 1 - np.exp(-np.exp((zp - g['mu']) / g['beta']))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
for a, ylog in zip(ax, (False, True)):
    a.plot(zp, np.clip(zp / 5.0, 0, 1), color=INK2, ls=':', lw=1.4, label=r'round 1: linear, 5 $\mu$m (normal incidence)')
    a.plot(zp, np.clip(zp / 3.1, 0, 1), color=BLUE, lw=2, label=r'linear, 3.1 $\mu$m (round 2)')
    a.plot(zp, eg, color=ORANGE, lw=2, label='physics profile (SIMS-anchored)')
    a.plot(zp, 0.03 + 0.97 * eg, color=AQUA, lw=1.6, ls='--', label='physics + 3 % surface floor')
    a.plot(zp, 1 - 0.58 * np.exp(-zp / 0.45), color=MAGENTA, lw=1.4, ls='-.', label=r'thin-backside Skipper ($\varepsilon_0$=0.42)')
    a.set_xlabel(r"depth below the back surface $z'$ ($\mu$m)"); a.grid(color=GRID, lw=0.5)
    if ylog:
        a.set_yscale('log'); a.set_ylim(1e-3, 1.2); a.set_xlim(0, 3); a.set_title('zoom on the onset (log scale)', fontsize=8, loc='left')
ax[0].set_ylabel(r'collection probability $\eta$'); ax[0].legend(fontsize=6.8, loc='lower right')
fig.tight_layout(); fig.savefig(os.path.join(FIG, 'explainer_pcc_profiles.png'), dpi=200); plt.close(fig)

# 3. 210Pb feed: points vs tracks
t_s = json.load(open(os.path.join(R, 'data', 'pcc', 'pcc_track_mc.json')))
t_j = json.load(open(os.path.join(R, 'data', 'pcc', 'pcc_track_mc_joy.json')))
k = np.arange(1, 31)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8), sharey=True)
for a, prof, title in zip(ax, ('linear3.1', 'phys'), (r'linear 3.1 $\mu$m profile', 'physics profile')):
    a.step(k, np.array(t_s['points'][prof])[1:31], where='mid', color=INK2, lw=1.6, ls='--', label='point deposits')
    a.step(k, np.array(t_s['tracks'][prof])[1:31], where='mid', color=YELLOW, lw=1.8, label='straight tracks')
    a.step(k, np.array(t_j['tracks'][prof])[1:31], where='mid', color=ORANGE, lw=2, label='scattering tracks (Joy MC)')
    a.set_yscale('log'); a.set_xlabel('collected electrons $k$'); a.set_title(title, fontsize=8.5, loc='left'); a.grid(color=GRID, lw=0.5)
ax[0].set_ylabel('events per kg yr per bin'); ax[0].legend(fontsize=7.5)
fig.tight_layout(); fig.savefig(os.path.join(FIG, 'explainer_pb210_feed.png'), dpi=200); plt.close(fig)


# 4. limits
def lim(name):
    r = json.load(open(os.path.join(INT, f'cpp_scan_{name}.json')))['result']
    m, s = np.array(r['mchi_MeV']), np.array(r['sigma_UL_cm2'])
    return m, np.where(s < 0.99e-26, s, np.nan)


fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
for a, med in zip(ax, ('heavy', 'light')):
    curves = [(f'Si_{med}_pattern_p100K_v2026-11-25', INK2, '--', 'CCDarkSens default'),
              (f'Si_{med}_pattern_p100K_mig_effmeas', BLUE, '-', 'our model, no $^{210}$Pb'),
              (f'Si_{med}_pattern_pcc_phys_mig_effmeas', YELLOW, '-', '+ $^{210}$Pb, point deposits'),
              (f'Si_{med}_pattern_pcctrack_joy_phys_floor0.03_today', AQUA, '-', '+ $^{210}$Pb, tracks, 3 % floor'),
              (f'Si_{med}_pattern_pcctrack_joy_phys_today', ORANGE, '-', '+ $^{210}$Pb, tracks')]
    lo = np.inf
    for name, c, ls, lab in curves:
        m, s = lim(name); a.loglog(m, s, color=c, ls=ls, lw=1.9 if ls == '-' else 1.5, label=lab); lo = min(lo, np.nanmin(s))
    a.set_ylim(lo / 3, lo * 3e5); a.set_xlim(0.5, 1000); a.grid(color=GRID, lw=0.5)
    a.set_title(f'{med} mediator, 1-5 e$^-$ projection', fontsize=8.5, loc='left'); a.set_xlabel(r'DM mass $m_\chi$ (MeV)')
ax[0].set_ylabel(r'$\bar\sigma_e$ 90% CL, 1 kg yr (cm$^2$)')
h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=3, fontsize=7.5, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.13, 1, 1)); fig.savefig(os.path.join(FIG, 'explainer_limits.png'), dpi=200); plt.close(fig)
print('figures written')

# 5. back-contact CCE models H0-H3: our solver (pcc_cce_models.py) vs P. Perez Cobo's curves (digitized, shifted by the 3.3 um stack)
from dmtargets.pcc_background import pcc_ne_spectrum_profile   # noqa: E402
cm = json.load(open(os.path.join(R, 'data', 'pcc', 'cce_models.json'))); cp = json.load(open(os.path.join(R, 'data', 'pcc', 'cce_ppc.json')))
zc = np.array(cm['z_um']); zq = np.array(cp['z_um'])
CC = {'H0': INK2, 'H1': BLUE, 'H2': ORANGE, 'H3': AQUA}
g = gumbel_profile(*FE55_SI_UM); eg = 1 - np.exp(-np.exp((zc - g['mu']) / g['beta']))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
for a, lg in zip(ax, (False, True)):
    a.plot(zc, eg, color='k', ls=':', lw=1.3, label='Gumbel fit used so far')
    for m, c in CC.items():
        a.plot(zc, cm['cce'][m], color=c, lw=1.8, label=f'{m} (our solver)')
        a.plot(zq, cp['cce']['PPC_' + m], color=c, lw=1.4, ls='--', label=f'{m} (P. Pérez Cobo)')
    a.plot(zq, cp['cce']['PPC_paper'], color=MAGENTA, lw=1.4, ls='--', label='DAMIC model (P. Pérez Cobo)')
    a.set_xlabel(r"depth below the Si surface $z'$ ($\mu$m)"); a.grid(color=GRID, lw=0.5)
    if lg:
        a.set_yscale('log'); a.set_ylim(1e-4, 1.2); a.set_xlim(0, 2); a.set_title('onset (log scale)', fontsize=8, loc='left')
    else:
        a.set_xlim(0, 7)
ax[0].set_ylabel('collection probability (CCE)')
h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=4, fontsize=6.6, bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(rect=(0, 0.17, 1, 1)); fig.savefig(os.path.join(FIG, 'explainer_cce_models.png'), dpi=200); plt.close(fig)
PB_ = 56e-9 * 86400 * 38.0 / (2.33 * 38.0 * 0.0675 / 1000.0) * 365.25
srcp = [dict(kind='surface', rate_per_kg_year=PB_, lambda_um=3.0, E_lo_eV=1000.0, E_hi_eV=60000.0)]
if 'points_feed' not in cp:
    cp['points_feed'] = {}
    for m, v in cp['cce'].items():
        pm = np.maximum.accumulate(np.array(v)) + 1e-12 * np.arange(len(v))
        cp['points_feed'][m] = np.asarray(pcc_ne_spectrum_profile(srcp, lambda e, _p=pm: np.interp(e, _p, zq), kmax=30, nE=60)['total']).tolist()
    json.dump(cp, open(os.path.join(R, 'data', 'pcc', 'cce_ppc.json'), 'w'), indent=1)
for m, f in cp['points_feed'].items():
    print(m, 'points k 1-5', round(float(np.sum(f[1:6])), 1))
