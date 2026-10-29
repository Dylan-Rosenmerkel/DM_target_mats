"""SrCd2Sb2 vs Si sensitivity (CCDarkSens C++ 90% CL, 1 kg yr, Asimov, profile likelihood): main result (8x8x6 response with large-q tail
and SOC correction, first-principles yield with effective-mass carriers, round 6) vs Si through the same chain and detector response.
Also: how far down in DM mass each reaches (kinematic thresholds and the mass where each limit crosses fixed cross sections).
Output: latex/figures/sensitivity_scs_vs_si.pdf/.png, data/benchmarks/sensitivity_reach.json
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
GREEN, INK, MUTED, GRID = '#1baf7a', '#222222', '#6b6b6b', '#e4e4e0'
L = json.load(open(os.path.expanduser('~/work/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits.json')))['limits']
V_MAX = (544.0 + 253.7) / 2.998e5                               # escape + Earth velocity, units of c
GAPS = {'SrCd2Sb2': 0.63, 'Si': 1.12}
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': MUTED, 'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.spines.top': False,
                     'axes.spines.right': False, 'legend.frameon': False})


def mmin(E_eV):                                                  # lightest DM able to deposit E: E <= m v_max^2 / 2
    return 2 * E_eV / V_MAX ** 2 / 1e6                           # MeV


def crossing(m, s, level):                                       # lightest mass where the limit reaches `level`
    m, s = np.asarray(m), np.asarray(s)
    ok = s <= level
    if not ok.any():
        return None
    i = int(np.argmax(ok))
    if i == 0:
        return float(m[0])
    return float(np.exp(np.interp(np.log(level), np.log([s[i], s[i - 1]]), np.log([m[i], m[i - 1]]))))


fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6), sharex=True)
reach = {'kinematic_min_mass_MeV': {k: {'1e (E=E_g)': mmin(v), '2e (E~3E_g)': mmin(3 * v)} for k, v in GAPS.items()}, 'crossings_MeV': {}}
for row, (an, tag, alab) in enumerate((('ne20_dc1e3', '_lq_ne20', r'$n_e=1$-20, $10^{-3}$ e$^-$/pix/day'),
                                         ('pattern_lowdc', '_lq', 'pattern analysis, low dark current'))):
    for col, med in enumerate(('heavy', 'light')):
        ax = axes[row, col]
        si = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'integration', f'cpp_scan_Si_{med}{tag}.json')))['result']
        sc = L[f'{an}|{med}|cascade_mc']
        ms = np.asarray(si['mchi_MeV']); ss = np.asarray(si['sigma_UL_cm2'])
        mc = np.asarray(sc['mchi_MeV']); sc_ = np.asarray(sc['sigma_UL_cm2'])
        keep = mc >= 0.9                                         # below ~1 MeV the limits sit at the kinematic edge (MC noise)
        ax.loglog(ms[ms >= 0.9], ss[ms >= 0.9], color=MUTED, lw=1.6, label='Si')
        ax.loglog(mc[keep], sc_[keep], color=GREEN, lw=2.0, label='SrCd$_2$Sb$_2$')
        g = np.geomspace(1, 1000, 400)
        a_ = np.exp(np.interp(np.log(g), np.log(ms), np.log(ss))); b_ = np.exp(np.interp(np.log(g), np.log(mc), np.log(sc_)))
        ax.fill_between(g, b_, a_, where=b_ < a_, color=GREEN, alpha=0.12, lw=0, label='SrCd$_2$Sb$_2$ better')
        for M in (1, 2, 10, 100):
            r = np.exp(np.interp(np.log(M), np.log(ms), np.log(ss))) / np.exp(np.interp(np.log(M), np.log(mc), np.log(sc_)))
            ax.annotate(f'{r:.2g}$\\times$', (M, np.exp(np.interp(np.log(M), np.log(mc), np.log(sc_)))), xytext=(0, -11),
                        textcoords='offset points', ha='center', fontsize=6.5, color=INK)
        ax.set_title(f'{alab}, {med} mediator', fontsize=7.5, loc='left')
        ax.grid(color=GRID, lw=0.5); ax.set_xlim(0.9, 1000)
        if col == 0:
            ax.set_ylabel(r'$\bar\sigma_e$ 90% CL (cm$^2$)')
        if row == 1:
            ax.set_xlabel(r'DM mass $m_\chi$ (MeV)')
        reach['crossings_MeV'][f'{an}|{med}'] = {f'{lv:.0e}': {'SrCd2Sb2': crossing(mc, sc_, lv), 'Si': crossing(ms, ss, lv)} for lv in (1e-34, 1e-36, 1e-38, 1e-40)}
axes[0, 0].legend(loc='upper right', fontsize=7)
fig.suptitle('Projected sensitivity, 1 kg yr: SrCd$_2$Sb$_2$ (DFT chain, SOC, first-principles yield) vs Si; numbers: Si / SrCd$_2$Sb$_2$', fontsize=8, x=0.02, ha='left')
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'sensitivity_scs_vs_si.pdf')); fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'sensitivity_scs_vs_si.png'), dpi=170)
json.dump(reach, open(os.path.join(ROOT, 'data', 'benchmarks', 'sensitivity_reach.json'), 'w'), indent=1)
print(json.dumps(reach, indent=1))
