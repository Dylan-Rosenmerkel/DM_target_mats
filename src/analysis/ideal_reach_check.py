"""Cross-check (2026-10-29, user question 'even Ge would do better'): ideal-detector reach (1 kg yr, 3 events, no background, every
deposit above the gap counts) for Si, Ge, SrCd2Sb2 from our dmchain packages, and Si, Ge from DarkELF's published loss-function
tables (independent anchor), all through the same rate code (CCDarkSens elf backend). Isolates the response + kinematics from yield,
dark current and statistics. Output: data/benchmarks/ideal_reach_check.json, latex/figures/ideal_reach_check.png"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys, tempfile
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), dmt_expand('~/work/ccd_build/src/python')]
from ccdarkphys.elf.entry import compute_dRdE
from dmtargets.material_response import from_reference_darkelf
D = dmt_expand('~/work/dmchain')
T = tempfile.mkdtemp()
PK = {'Si (ours)': f'{D}/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5', 'Ge (ours)': f'{D}/Ge/darkelf_recipe_k8/Ge_darkelf_recipe_k8_lq.mrp.h5',
      'SrCd2Sb2 (ours)': f'{D}/SrCd2Sb2/tb09_k886_r2z_ecut100/SrCd2Sb2_tb09_k886_r2z_ecut100_lq.mrp.h5'}
for t in ('Si', 'Ge'):
    PK[f'{t} (DarkELF table)'] = from_reference_darkelf(t).save(os.path.join(T, f'{t}_ref.mrp.h5'))
HALO = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)
M = np.geomspace(0.15, 1000, 26)
out = {}
for name, p in PK.items():
    out[name] = {}
    for med in ('heavy', 'light'):
        s = []
        for m in M:
            r = compute_dRdE(None, med, m * 1e6, 1e-37, HALO, binsize_eV=0.01, elf_h5=p)
            N = np.trapezoid(r['dRdE_kg_year_eV'], r['E_eV'])
            s.append(3e-37 / N if N > 0 else None)
        out[name][med] = s
    print(name, 'gap', r['meta']['band_gap_eV'], {md: ['%.2g' % x if x else '-' for x in out[name][md][::5]] for md in out[name]}, flush=True)
out['masses_MeV'] = M.tolist()
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'ideal_reach_check.json'), 'w'), indent=1)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
C = {'Si (ours)': ('#6b6b6b', '-'), 'Si (DarkELF table)': ('#6b6b6b', ':'), 'Ge (ours)': ('#2a78d6', '-'), 'Ge (DarkELF table)': ('#2a78d6', ':'),
     'SrCd2Sb2 (ours)': ('#1baf7a', '-')}
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.2))
for i, med in enumerate(('heavy', 'light')):
    for n, (c, ls) in C.items():
        y = np.array([v if v else np.nan for v in out[n][med]])
        ax[i].loglog(M, y, color=c, ls=ls, lw=1.6, label=n.replace('2', '$_2$') if 'SrCd' in n else n)
    ax[i].set_title(f'ideal detector, 1 kg yr, 3 events, {med} mediator', fontsize=7.5, loc='left'); ax[i].set_xlabel(r'$m_\chi$ (MeV)')
    ax[i].grid(color='#e4e4e0', lw=0.5)
ax[0].set_ylabel(r'$\bar\sigma_e$ (cm$^2$)'); ax[0].legend(fontsize=6.5, frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'ideal_reach_check.png'), dpi=170)
