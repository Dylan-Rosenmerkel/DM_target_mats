"""All materials done so far on one sensitivity figure (2026-10-29).
Top row: CCDarkSens C++ 90% CL, 1 kg yr (Skipper-CCD response: pattern analysis at low dark current, solid; n_e=1-20 at 1e-3
e-/pix/day, dashed) for Si, SrCd2Sb2 (main result) and GaAs (new-material chain test) through the same chain. Si uses the measured
yield (Lewis 2025) since 2026-11-25; the p100K Si curve (pattern, low DC) is drawn dotted for comparison.
Bottom row: ideal detector (3 signal events, no background, every deposit above the gap counts), the setting of the earlier keV-scale
SrSn2As2 plots (k.p massive-Dirac + DFT RPA, 2Delta = 45 meV; data/calculations/srsn2as2_full_elf_reach.json), with Si and SrCd2Sb2
computed the same way from their chain rate files (sigma_3ev = 3 sigma_ref / N(sigma_ref)): this isolates what the gap alone buys.
SrSn2Sb2 (2026-11-02): DFT chain with the SOC-only gap emulated (r2SCAN+SOC 32 meV); its CCD limits undercount (n_e > 20 above ~3 eV).
Output: latex/figures/sensitivity_all.pdf/.png
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import glob, json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
W = dmt_expand('~/work')
GREEN, BLUE, ORANGE, MUTED, INK, GRID = '#1baf7a', '#2a78d6', '#eb6834', '#6b6b6b', '#222222', '#e4e4e0'
CEIL = 1e-21
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})


def lim(path, key=None):
    d = json.load(open(path))
    r = d['limits'][key] if key else d['result']
    if not r:
        return None
    m, s = np.asarray(r['mchi_MeV']), np.asarray(r['sigma_UL_cm2'])
    ceil = CEIL if key else 0.99e-26       # cpp_scan files: masses with no sensitivity report the sigma-grid top (1e-26), not a limit
    return m[s < ceil], s[s < ceil]


def ideal(rate_dir, sig='1.0e-30'):
    """3-event, background-free reach from the chain's rate files (events/kg/yr/eV at sigma_ref), all deposits above the gap."""
    out = []
    for f in glob.glob(os.path.join(rate_dir, f'*_s{sig}.csv')):
        m = float(f.split('_m')[-1].split('_s')[0])
        d = np.array([l.split(',') for l in open(f) if l[0] not in '#E'], float)
        N = np.trapezoid(d[:, 1], d[:, 0])
        if N > 0:
            out.append((m, 3 * float(sig) / N))
    out.sort()
    return np.array(out).T


SCS = f'{W}/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100_soc'
# Si reference (2026-11-25): the MEASURED Si yield (Lewis et al. 2025, card variant 'lewis2025'); CCDarkSens' p100K table (fitted to
# 300 K photon data) is drawn thin dotted as the Si yield systematic. 'x better than Si' numbers: src/analysis/better_than_si.py.
SI_P100K = lambda an, med: lim(f'{ROOT}/data/benchmarks/integration/cpp_scan_Si_{med}{"_lq" if an == "pattern_lowdc" else "_lq_ne20"}.json')
CCD = {'Si (measured yield, Lewis 2025)': (MUTED, lambda an, med: lim(f'{ROOT}/data/benchmarks/integration/cpp_scan_Si_{med}_{"pattern" if an == "pattern_lowdc" else "ne20"}_lewis2025_v2026-11-25.json')),
       'SrCd$_2$Sb$_2$': (GREEN, lambda an, med: lim(f'{SCS}/limits.json', f'{an}|{med}|cascade_mc')),
       'GaAs (chain test)': (BLUE, lambda an, med: lim(f'{W}/dmchain/GaAs/newmat/limits.json', f'{an}|{med}|cascade_mc')),
       'SrCd$_2$As$_2$ (TB09 0.99 eV)': ('#c9a227', lambda an, med: lim(f'{W}/dmchain/SrCd2As2/newmat/limits.json', f'{an}|{med}|cascade_mc')),
       'SrSn$_2$Sb$_2$ (direct 94 meV, dense-k)': ('#7b3fbf', lambda an, med: lim(f'{W}/dmchain/SrSn2Sb2/densek_kp/limits.json', f'{an}|{med}|cascade_mc')),
       'SrSn$_2$As$_2$ (47 meV, dense-k)': ('#e8692f', lambda an, med: lim(f'{W}/dmchain/SrSn2As2/densek_wan/limits.json', f'{an}|{med}|cascade_mc'))}
fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.0), sharex=True)
for col, med in enumerate(('heavy', 'light')):
    ax = axes[0, col]
    for name, (c, get) in CCD.items():
        for an, ls in (('pattern_lowdc', '-'), ('ne20_dc1e3', '--')):
            try:
                r = get(an, med)
            except (FileNotFoundError, KeyError):
                r = None
            if r is not None and len(r[0]):
                ax.loglog(*r, color=c, ls=ls, lw=1.8 if ls == '-' else 1.0, label=name if ls == '-' else None)
    r = SI_P100K('pattern_lowdc', med)
    if r is not None and len(r[0]):
        ax.loglog(*r, color=MUTED, ls=':', lw=0.9, label='Si, CCDarkSens p100K yield')
    ax.set_title(f'Skipper-CCD projection (CCDarkSens), {med} mediator', fontsize=7.5, loc='left')
    ax = axes[1, col]
    si = ideal(f'{W}/ccd_trial/Si_{med}_lq_lowmass/rates_dE0.01')
    sc = ideal(f'{SCS}/limits/pattern_lowdc_{med}_cascade_mc/rates_dE0.01')
    if not len(si) or not len(sc):          # rate caches deleted (disk cleanup 2026-11-03): same ideal reach from ideal_reach_check.json
        ic = json.load(open(f'{ROOT}/data/benchmarks/ideal_reach_check.json'))
        mm = np.asarray(ic['masses_MeV'], float)
        cv = lambda k: (mm, np.array([v if v else np.nan for v in ic[k][med]], float))
        si, sc = cv('Si (ours)'), cv('SrCd2Sb2 (ours)')
    ax.loglog(si[0], si[1], color=MUTED, lw=1.6, label='Si (gap 1.11 eV)')
    ax.loglog(sc[0], sc[1], color=GREEN, lw=1.8, label='SrCd$_2$Sb$_2$ (gap 0.63 eV)')
    sa = json.load(open(f'{ROOT}/data/calculations/srsn2as2_full_elf_reach.json'))
    ax.loglog(np.asarray(sa['masses']) / 1e6, sa['res']['full: kp + DFT RPA'][med], color=ORANGE, lw=1.8,
              label='SrSn$_2$As$_2$ (k$\\cdot$p Dirac + DFT, 2$\\Delta$=45 meV)')
    sb = json.load(open(f'{ROOT}/data/benchmarks/ideal_reach_srsn2sb2.json'))
    ax.loglog(np.asarray(sb['masses_MeV']), np.array([v if v else np.nan for v in sb['SrSn2Sb2'][med]]) * (3 / 2.3) * 1e-3, color='#7b3fbf', lw=1.8,
              label='SrSn$_2$Sb$_2$ (DFT chain, 32 meV)')
    ax.set_title(f'ideal detector (3 events, no background), {med} mediator', fontsize=7.5, loc='left')
    ax.set_xlabel(r'DM mass $m_\chi$ (MeV)')
for ax in axes.flat:
    ax.grid(color=GRID, lw=0.5); ax.set_xlim(0.01, 1000)
for r in (0, 1):
    axes[r, 0].set_ylabel(r'$\bar\sigma_e$ 90% CL (cm$^2$)')
axes[0, 0].legend(fontsize=6.5, loc='upper right'); axes[1, 0].legend(fontsize=6.5, loc='center right')
axes[0, 1].text(0.97, 0.80, 'solid: pattern, low DC\ndashed: $n_e$=1-20, $10^{-3}$ e$^-$/pix/day', transform=axes[0, 1].transAxes,
                ha='right', va='top', fontsize=6.5, color=INK)
fig.tight_layout()
fig.savefig(f'{ROOT}/latex/figures/sensitivity_all.pdf'); fig.savefig(f'{ROOT}/latex/figures/sensitivity_all.png', dpi=170)
