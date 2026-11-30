"""SrCd2Sb2 vs Si sensitivity (CCDarkSens C++ 90% CL, 1 kg yr, Asimov, profile likelihood): main result (8x8x6 response with large-q tail
and SOC correction, first-principles yield with effective-mass carriers, round 6) vs Si through the same chain and detector response.
Also: how far down in DM mass each reaches (kinematic thresholds and the mass where each limit crosses fixed cross sections).
Low-mass fix (2026-10-29): grid from 0.1 MeV, 0.01 eV spectra, explicit gap rows in P(n_e|E); points where the scan found no limit
(UL at the sigma-grid ceiling) are dropped. Faint dashed: the pre-fix SrCd2Sb2 curve (0.5 MeV grid start, 0.25 eV C++ bins).
Output: latex/figures/sensitivity_scs_vs_si.pdf/.png, data/benchmarks/sensitivity_reach.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
GREEN, INK, MUTED, GRID = '#1baf7a', '#222222', '#6b6b6b', '#e4e4e0'
L = json.load(open(dmt_expand('~/work/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits.json')))['limits']
V_MAX = (544.0 + 253.7) / 2.998e5                               # escape + Earth velocity, units of c
GAPS = {'SrCd2Sb2': 0.63, 'Si': 1.11}                          # gaps the rate files use (material cards)
CEIL = 1e-21                                                     # UL at/above this = no limit (grid ceiling 1e-20)
PRE = dmt_expand('~/work/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits_pre_lowmass_fix.json')
L0 = json.load(open(PRE))['limits'] if os.path.exists(PRE) else {}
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
        ks, kc = ss < CEIL, sc_ < CEIL
        ms, ss, mc, sc_ = ms[ks], ss[ks], mc[kc], sc_[kc]
        ax.loglog(ms, ss, color=MUTED, lw=1.6, label='Si')
        ax.loglog(mc, sc_, color=GREEN, lw=2.0, label='SrCd$_2$Sb$_2$')
        if f'{an}|{med}|cascade_mc' in L0:
            o = L0[f'{an}|{med}|cascade_mc']
            ax.loglog(o['mchi_MeV'], o['sigma_UL_cm2'], color=GREEN, lw=0.8, ls='--', alpha=0.6, label='SrCd$_2$Sb$_2$ before fix')
        for mat, Eg in GAPS.items():
            ax.axvline(mmin(Eg), color=GREEN if mat != 'Si' else MUTED, lw=0.6, ls=':')
        g = np.geomspace(max(ms[0], mc[0]), 1000, 400)
        a_ = np.exp(np.interp(np.log(g), np.log(ms), np.log(ss))); b_ = np.exp(np.interp(np.log(g), np.log(mc), np.log(sc_)))
        ax.fill_between(g, b_, a_, where=b_ < a_, color=GREEN, alpha=0.12, lw=0, label='SrCd$_2$Sb$_2$ better')
        for M in (0.5, 1, 10, 100):                               # ratios at the shared grid point nearest M (no interpolation)
            i = int(np.argmin(abs(np.log(mc / M)))); j = np.flatnonzero(np.isclose(ms, mc[i], rtol=1e-4))
            if not j.size:
                continue
            ax.annotate(f'{ss[j[0]] / sc_[i]:.2g}$\\times$', (mc[i], sc_[i]), xytext=(0, -11),
                        textcoords='offset points', ha='center', fontsize=6.5, color=INK)
        ax.text(0.97, 0.96, f'lightest mass with a limit:\nSrCd$_2$Sb$_2$ {mc[0]:.2f} MeV, Si {ms[0]:.2f} MeV', transform=ax.transAxes,
                fontsize=6.5, color=INK, va='top', ha='right')
        ax.set_title(f'{alab}, {med} mediator', fontsize=7.5, loc='left')
        ax.grid(color=GRID, lw=0.5); ax.set_xlim(0.1, 1000)
        if col == 0:
            ax.set_ylabel(r'$\bar\sigma_e$ 90% CL (cm$^2$)')
        if row == 1:
            ax.set_xlabel(r'DM mass $m_\chi$ (MeV)')
        reach['crossings_MeV'][f'{an}|{med}'] = {f'{lv:.0e}': {'SrCd2Sb2': crossing(mc, sc_, lv), 'Si': crossing(ms, ss, lv)} for lv in (1e-26, 1e-28, 1e-30, 1e-32, 1e-34, 1e-36, 1e-38, 1e-40)}
        reach.setdefault('lightest_mass_with_limit_MeV', {})[f'{an}|{med}'] = {'SrCd2Sb2': float(mc[0]), 'Si': float(ms[0])}
axes[0, 0].legend(loc='lower left', fontsize=6.5)
fig.suptitle('Projected sensitivity, 1 kg yr: SrCd$_2$Sb$_2$ vs Si (same chain); numbers: Si / SrCd$_2$Sb$_2$; dotted: 1e$^-$ kinematic floors', fontsize=8, x=0.02, ha='left')
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'sensitivity_scs_vs_si.pdf')); fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'sensitivity_scs_vs_si.png'), dpi=170)
json.dump(reach, open(os.path.join(ROOT, 'data', 'benchmarks', 'sensitivity_reach.json'), 'w'), indent=1)
print(json.dumps(reach, indent=1))
