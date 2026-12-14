"""H0-H3 back-contact charge-collection models (dmtargets.cce_models), calibrated so that H2 (incomplete ionization + Slotboom BGN,
135 K) reproduces the user's physics-model points 10/50/90 % at 1.7/3.1/4.0 um; H0 (diffusion only), H1 (ideal built-in field) and H3
(del Alamo BGN) then use the same doping profile and surface. Outputs:
  data/pcc/cce_models.json : z grid, CCE(z') per model, calibration, crossings, onset values, 210Pb point-deposit feed per bin
  latex/figures/explainer_cce_models.png : the profiles (linear and onset log zoom) with the user's Gumbel fit for reference
The 210Pb TRACK feeds and limits come from pcc_track_mc.py / pcc_track_scans.py with PROFILE_SET=cce (queue 40).
2026-12-14: the SIMS plateau is the poly (user), so the Si profile has no plateau; the fit has two shape parameters (lam1, lam2) and
z_p is fixed at 0 (it had fitted to 1.4e-5 um anyway).
"""
import json, os, sys
import numpy as np
from scipy.optimize import minimize
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
from dmtargets.cce_models import cce, crossings, doping   # noqa: E402
from dmtargets.pcc_background import gumbel_profile, pcc_ne_spectrum_profile   # noqa: E402

z = np.linspace(0, 8, 1601); TGT = np.array([1.7, 3.1, 4.0])


def loss(x):
    lam2, lam1 = x
    if lam2 < 0.2 or lam1 < 0.2:
        return 1e3
    c = np.array(crossings(z, cce('H2', z, lam2=lam2, lam1=lam1)))
    return float(np.sum((c - TGT) ** 2)) if np.all(np.isfinite(c)) else 1e3


r = min((minimize(loss, x0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-8)) for x0 in ([0.45, 0.47], [0.46, 0.59])),
        key=lambda q: q.fun)
dop = dict(lam2=float(r.x[0]), lam1=float(r.x[1]))
MODELS = {'H0': 'H0: diffusion only', 'H1': 'H1: ideal built-in field', 'H2': 'H2: + incompl. ionization, Slotboom BGN',
          'H3': 'H3: + incompl. ionization, del Alamo BGN'}
prof = {m: cce(m, z, **dop) for m in MODELS}
PB = 56e-9 * 86400 * 38.0 / (2.33 * 38.0 * 0.0675 / 1000.0) * 365.25
src = [dict(kind='surface', rate_per_kg_year=PB, lambda_um=3.0, E_lo_eV=1000.0, E_hi_eV=60000.0)]
out = dict(calibration=dict(dop, z_p=0.0, rms_um=float(np.sqrt(r.fun / 3))), z_um=z.tolist(), cce={m: p.tolist() for m, p in prof.items()},
           crossings={}, onset={}, points_feed={})
for m, p in prof.items():
    out['crossings'][m] = crossings(z, p)
    out['onset'][m] = {f'{q:g}': float(np.interp(q, z, p)) for q in (0.0, 0.25, 0.5, 1.0, 1.5)}
    pm = np.maximum.accumulate(p) + 1e-12 * np.arange(len(p))
    feed = pcc_ne_spectrum_profile(src, lambda e, _p=pm: np.interp(e, _p, z), kmax=30, nE=60)['total']
    out['points_feed'][m] = np.asarray(feed).tolist()
    print(f'{m}: 10/50/90 % at ' + '/'.join(f'{c:.2f}' for c in out['crossings'][m]) + ' um; eta(0, 0.5, 1 um) = ' +
          ', '.join(f"{out['onset'][m][k]:.1e}" for k in ('0', '0.5', '1')) + f'; 210Pb points k 1-5: {np.sum(feed[1:6]):.3g}', flush=True)
print('calibration', out['calibration'])
json.dump(out, open(os.path.join(R, 'data', 'pcc', 'cce_models.json'), 'w'), indent=1)

g = gumbel_profile(1.7, 3.1, 4.0); eg = 1 - np.exp(-np.exp((z - g['mu']) / g['beta']))
COL = {'H0': '#666666', 'H1': '#257de0', 'H2': '#f47230', 'H3': '#00b894'}
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.7), gridspec_kw=dict(width_ratios=[1, 1, 0.8]))
for a, lg in zip(ax[:2], (False, True)):
    a.plot(z, eg, color='k', ls=':', lw=1.3, label='our Gumbel fit (reports)')
    for m, lab in MODELS.items():
        a.plot(z, prof[m], color=COL[m], lw=1.8, label=lab)
    a.set_xlabel(r"depth below the Si surface $z'$ ($\mu$m)"); a.grid(color='#e4e4e0', lw=0.5)
    if lg:
        a.set_yscale('log'); a.set_ylim(1e-6, 1.2); a.set_xlim(0, 3); a.set_title('onset (log scale)', fontsize=8, loc='left')
    else:
        a.set_xlim(0, 7)
ax[0].set_ylabel(r'CCE $=P$(hole reaches bulk)'); ax[0].legend(fontsize=6.3, loc='lower right')
zz = np.linspace(0, 6, 400)
ax[2].semilogy(zz, doping(zz, **dop), color='k', lw=1.5); ax[2].set_xlabel(r"$z'$ ($\mu$m)"); ax[2].set_ylabel(r'P doping (cm$^{-3}$)')
ax[2].set_ylim(1e14, 1e21); ax[2].grid(color='#e4e4e0', lw=0.5); ax[2].set_title('calibrated doping', fontsize=8, loc='left')
fig.tight_layout(); fig.savefig(os.path.join(R, 'latex', 'figures', 'explainer_cce_models.png'), dpi=200); plt.close(fig)
