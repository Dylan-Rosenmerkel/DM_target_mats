"""Near-threshold yield and its effect on the SrCd2Sb2 reach (report T10).
(a) P(n >= 2 | E) of the two cascade models (golden-rule 'rk', constant-probability 'const'; round-2 joint fits) for Si and SrCd2Sb2,
    with Si's p100K table (CCDarkSens; measured photon quantum yields).
(b) CCDarkSens C++ 90% CL limits, n_e = 1-20 analysis, heavy mediator: SrCd2Sb2 (8x8x6 production) with both yield models vs Si.
Data: ~/work/yield_univ/*_dosx.npz, ~/work/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits.json, data/benchmarks/integration/cpp_scan_Si_*.
Output: latex/figures/yield_band.pdf/.png
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(ROOT, 'src'))
from yield_fit_v2 import load, model
BLUE, ORANGE, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#222222', '#6b6b6b', '#e4e4e0'
PAR = {'rk': (11450.5, 1.4), 'const': (23.575, 1.8)}            # round-3 calibrations (yield_fit_v3.json)

fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 3.2))
E = np.linspace(1.0, 8.0, 36)
for mat, Eg, hw, ls in (('SrCd2Sb2', 0.63, 0.022, '-'), ('Si', 1.16, 0.063, ':')):
    d = load(mat)
    for kind, col in (('rk', BLUE), ('const', ORANGE)):
        mc = model(kind, d, Eg, hw, *PAR[kind])
        a1.plot(E, [(mc.pairs(e, 1500) >= 2).mean() for e in E], ls=ls, color=col, lw=1.6 if ls == '-' else 1.2,
                label=f'{mat.replace("2", "$_2$")}, {"golden-rule" if kind == "rk" else "constant"}')
T = np.loadtxt(os.path.expanduser('~/work/ccd_build/src/data/p100K_table.csv'), delimiter=',')
a1.plot(T[:, 0], T[:, 2:].sum(1) / np.maximum(T[:, 1:].sum(1), 1e-12), color=INK, lw=1, ls='--', label='Si p100K (measured QY)')
a1.set_xlim(1, 8); a1.set_ylim(0, 1.02); a1.set_xlabel('deposited energy E (eV)'); a1.set_ylabel(r'$P(n_e \geq 2\,|\,E)$')
a1.set_title('(a) second electron near threshold', fontsize=8, loc='left'); a1.legend(fontsize=6, frameon=False)
L = json.load(open(os.path.expanduser('~/work/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits.json')))['limits']
for var, col, lab in (('cascade_mc', BLUE, 'SrCd$_2$Sb$_2$, golden-rule yield'), ('cascade_mc_alt_const', ORANGE, 'SrCd$_2$Sb$_2$, constant-model yield')):
    v = L[f'ne20_dc1e3|heavy|{var}']; a2.loglog(v['mchi_MeV'], v['sigma_UL_cm2'], color=col, lw=1.6, label=lab)
s = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'integration', 'cpp_scan_Si_heavy_lq_ne20.json')))['result']
a2.loglog(s['mchi_MeV'], s['sigma_UL_cm2'], color=MUTED, lw=1.2, label='Si (same response chain)')
a2.set_xlim(0.5, 1000); a2.set_xlabel(r'$m_\chi$ (MeV)'); a2.set_ylabel(r'$\bar\sigma_e$ 90% CL (cm$^2$)')
a2.set_title(r'(b) $n_e$=1-20, heavy mediator, 1 kg yr', fontsize=8, loc='left'); a2.legend(fontsize=6, frameon=False)
for ax in (a1, a2):
    ax.grid(color=GRID, lw=0.5); ax.tick_params(labelsize=7)
fig.tight_layout()
fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'yield_band.pdf')); fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'yield_band.png'), dpi=160)
