"""SrSn2Sb2 (dmchain new-material run, r2SCAN+SOC gap 32 meV, SOC-only gap emulated) ideal-detector reach in the SPLENDOR Fig. 9
setting (light mediator, 1 g yr, 2.3 events, every deposit above the gap counts) and the heavy mediator, vs Si / SrCd2Sb2 / the
SrSn2As2 k.p+DFT model / Eu5In2Sb6 (read off arXiv:2507.17782 Fig. 9). Uses the large-q-extended package (no SOC correction factor:
the soc stage's near-gap ratio is reported separately). Output: data/benchmarks/ideal_reach_srsn2sb2.json, latex/figures/splendor_compare_srsn2sb2.png"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), dmt_expand('~/work/ccd_build/src/python')]
from ccdarkphys.elf.entry import compute_dRdE
D = dmt_expand('~/work/dmchain')
PK = {'SrSn2Sb2': f'{D}/SrSn2Sb2/newmat/SrSn2Sb2_newmat_lq.mrp.h5', 'SrCd2Sb2': f'{D}/SrCd2Sb2/tb09_k886_r2z_ecut100/SrCd2Sb2_tb09_k886_r2z_ecut100_lq.mrp.h5',
      'Si': f'{D}/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5'}
HALO = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)
M = np.geomspace(0.008, 1000, 33)                       # MeV
EXPO, NEV = 1e-3, 2.3                                   # kg yr, events (90% CL, no background)
out = {'masses_MeV': M.tolist()}
for name, p in PK.items():
    out[name] = {}
    for med in ('light', 'heavy'):
        s = []
        for m in M:
            r = compute_dRdE(None, med, m * 1e6, 1e-37, HALO, binsize_eV=0.002 if name == 'SrSn2Sb2' else 0.01, elf_h5=p)
            N = np.trapezoid(r['dRdE_kg_year_eV'], r['E_eV']) * EXPO
            s.append(NEV * 1e-37 / N if N > 0 else None)
        out[name][med] = s
    print(name, 'gap', r['meta']['band_gap_eV'], 'light', ['%.2g' % x if x else '-' for x in out[name]['light'][::4]], flush=True)
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'ideal_reach_srsn2sb2.json'), 'w'), indent=1)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sa = json.load(open(os.path.join(ROOT, 'data', 'calculations', 'srsn2as2_full_elf_reach.json')))
eu = np.array([[18.5, 1e-32], [20, 1e-34], [25, 3e-37], [30, 1e-37], [50, 2e-38], [100, 7.5e-39], [300, 1.6e-38], [1000, 5e-38], [3000, 2e-37], [10000, 8e-37]])
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3))
C = {'Si': ('#6b6b6b', 'Si (chain, 1.11 eV)'), 'SrCd2Sb2': ('#1baf7a', 'SrCd$_2$Sb$_2$ (chain, 0.63 eV)'), 'SrSn2Sb2': ('#7b3fbf', 'SrSn$_2$Sb$_2$ (chain, 32 meV)')}
for i, med in enumerate(('light', 'heavy')):
    for n, (c, lab) in C.items():
        y = np.array([v if v else np.nan for v in out[n][med]])
        ax[i].loglog(M * 1e3, y, color=c, lw=1.8, label=lab)
    ax[i].loglog(np.asarray(sa['masses']) / 1e3, np.asarray(sa['res']['full: kp + DFT RPA'][med]) * (NEV / 3) / EXPO, color='#eb6834', lw=1.4,
                 ls='--', label='SrSn$_2$As$_2$ (k$\\cdot$p+DFT model, 45 meV)')
    if med == 'light':
        ax[i].loglog(eu[:, 0], eu[:, 1], color='#d62728', lw=1.2, ls=':', label='Eu$_5$In$_2$Sb$_6$ (SPLENDOR Fig. 9, by eye)')
    ax[i].set_xlim(5, 1e6); ax[i].set_xlabel(r'$m_\chi$ (keV)'); ax[i].grid(color='#e4e4e0', lw=0.5)
    ax[i].set_title(f'ideal detector, 1 g yr, no bkg, {med} mediator', fontsize=7.5, loc='left')
ax[0].set_ylabel(r'$\bar\sigma_e$ 90% CL (cm$^2$)'); ax[0].legend(fontsize=6, frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'splendor_compare_srsn2sb2.png'), dpi=170)
