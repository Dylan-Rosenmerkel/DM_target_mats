"""Back-of-envelope reach of a doped-silicon (Si:P) detector for DM-electron scattering.

Target = dopant electrons (hydrogenic loss function, hydrogenic.py; threshold E_I = 45 meV) + the Si valence band (dmchain Si
package; threshold 1.1 eV). Rates from the dielectric formalism (CCDarkSens elf backend: light F = (alpha m_e/q)^2 and heavy F = 1
mediators). Each dopant ionization gives one electron (Du et al.: no secondary dopant ionization below the Mott density); valence
events count as >= 1 electron. Counting experiments:
  A: 1 g day, 450 dark counts / g day (SENSEI at MINOS level)  -> N_90 = 1.28 sqrt(B)   (B known)
  B: 100 g day, no dark counts                                 -> N_90 = 2.3
  C: 1 kg yr, no dark counts                                   -> N_90 = 2.3
Halo: CCDarkSens standard (rho 0.3 GeV/cm3, v0 238, vE 253.7, vesc 544 km/s); Du et al. used rho 0.4, v0 220, vesc 500, vE 240.
Output: doped_si/results/reach.json, doped_si/results/reach.png
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../src'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..', 'src'), dmt_expand('~/work/ccd_build/src/python')]
from hydrogenic import build_package
from ccdarkphys.elf.entry import compute_dRdE

W = dmt_expand('~/work/doped_si'); os.makedirs(W, exist_ok=True)
OUT = os.path.join(HERE, 'results'); os.makedirs(OUT, exist_ok=True)
HALO = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)
SI = dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
PK = {f'{n:.0e}': build_package(n, os.path.join(W, f'SiP_{n:.0e}.mrp.h5')) for n in (1e17, 1e18)}
M = np.geomspace(0.003, 1000, 46)                                        # MeV
EXPO = {'A: 1 g day, 450 DC/g day': (1 / 365.25e3, 1.28 * np.sqrt(450.0)), 'B: 100 g day, 0 DC': (0.1 / 365.25, 2.3),
        'C: 1 kg yr, 0 DC': (1.0, 2.3)}


def N_per_kgyr(path, med, m, binsize):
    r = compute_dRdE(None, med, m * 1e6, 1e-37, HALO, binsize_eV=binsize, elf_h5=path, nq=300)
    return float(np.trapezoid(r['dRdE_kg_year_eV'], r['E_eV']))         # events/kg/yr at sigma_e = 1e-37


rates = {}
for med in ('light', 'heavy'):
    for key, path, bs in [('valence', SI, 0.02)] + [(f'dopant n_D={k}', p, 0.002) for k, p in PK.items()]:
        rates[f'{med}|{key}'] = [N_per_kgyr(path, med, m, bs) for m in M]
        print(med, key, ['%.2g' % x for x in rates[f'{med}|{key}'][::9]], flush=True)
res = {'masses_MeV': M.tolist(), 'rates_per_kgyr_at_1e-37': rates, 'limits': {}}
for med in ('light', 'heavy'):
    val = np.array(rates[f'{med}|valence'])
    for nd in PK:
        tot = val + np.array(rates[f'{med}|dopant n_D={nd}'])
        for lab, (expo, n90) in EXPO.items():
            with np.errstate(divide='ignore'):
                res['limits'][f'{med}|n_D={nd}|{lab}'] = np.where(tot > 0, n90 * 1e-37 / (tot * expo), np.nan).tolist()
    for lab, (expo, n90) in EXPO.items():
        with np.errstate(divide='ignore'):
            res['limits'][f'{med}|undoped Si|{lab}'] = np.where(val > 0, n90 * 1e-37 / (val * expo), np.nan).tolist()
json.dump(res, open(os.path.join(OUT, 'reach.json'), 'w'), indent=1)

import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
LM = dmt_expand('~/work/ccd_build/src/data/previous_limits/light_mediator')


def pub(f):
    rows = []
    for l in open(os.path.join(LM, f)):
        l = l.replace(',', ' ').split()
        try:
            rows.append((float(l[0]), float(l[1])))
        except (ValueError, IndexError):
            pass
    a = np.array(sorted(rows)); return a[:, 0], a[:, 1]


fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.4))
COL = {'A': '#d62728', 'B': '#eb6834', 'C': '#2a78d6'}
for i, med in enumerate(('light', 'heavy')):
    a = ax[i]
    if med == 'light':
        m, s = pub('Freeze_in_limit.csv'); a.loglog(m, s, color='#222222', lw=1.2, label='freeze-in')
    m, s = pub('direct_detection_envelope.csv') if med == 'light' else (None, None)
    if m is not None:
        a.fill_between(m, s, 1e-20, color='#cccccc', alpha=0.6, lw=0, label='existing direct detection')
    for lab in EXPO:
        c = COL[lab[0]]
        a.loglog(M, res['limits'][f'{med}|n_D=1e+18|{lab}'], color=c, lw=1.8, label=f'Si:P $10^{{18}}$, {lab}')
        a.loglog(M, res['limits'][f'{med}|n_D=1e+17|{lab}'], color=c, lw=0.9, ls='--')
        a.loglog(M, res['limits'][f'{med}|undoped Si|{lab}'], color=c, lw=0.8, ls=':')
    a.set_xlim(3e-3, 1e3); a.set_ylim(1e-44 if med == 'heavy' else 1e-42, 1e-26)
    a.set_xlabel('$m_\\chi$ (MeV)'); a.grid(color='#e4e4e0', lw=0.5)
    a.set_title(f'{med} mediator (solid $10^{{18}}$, dashed $10^{{17}}$ cm$^{{-3}}$, dotted undoped)', fontsize=7, loc='left')
ax[0].set_ylabel('$\\bar\\sigma_e$ 90% CL (cm$^2$)'); ax[0].legend(fontsize=5.6, frameon=False, loc='upper right')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'reach.png'), dpi=170)
