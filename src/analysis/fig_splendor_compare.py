"""Like-for-like comparison with SPLENDOR (arXiv:2507.17782, Fig. 9): same idealised setting -- light (ultralight) mediator,
1 g yr, no background, 100% efficiency, every deposit above the gap gives >= 1 e- (single-e- sensitivity), 90% CL = 2.3 events.
(a) Lightest kinematically accessible mass vs gap (their Fig. 1): m_min = 2 E_g / (v_esc + v_E)^2, with our materials and Eu5In2Sb6.
(b) Reach: Si and SrCd2Sb2 from the dmchain rate files (light mediator), SrSn2As2 (k.p massive Dirac + DFT, 2Delta = 45 meV,
    data/calculations/srsn2as2_full_elf_reach.json, rescaled 1 kg yr/3 ev -> 1 g yr/2.3 ev), and the Eu5In2Sb6 curve read by eye
    off their Fig. 9 (approximate, +-0.2 dex).
Output: latex/figures/splendor_compare.pdf/.png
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
GREEN, ORANGE, RED, MUTED, INK, GRID = '#1baf7a', '#eb6834', '#d62728', '#6b6b6b', '#222222', '#e4e4e0'
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
VMAX = (544.0 + 253.7) / 2.998e5
EXPO, NEV = 1e-3, 2.3                                   # kg yr, events at 90% CL with no background


def ideal(rate_dir, sig='1.0e-30'):
    out = []
    for f in glob.glob(os.path.join(rate_dir, f'*_s{sig}.csv')):
        m = float(f.split('_m')[-1].split('_s')[0])
        d = np.array([l.split(',') for l in open(f) if l[0] not in '#E'], float)
        N = np.trapezoid(d[:, 1], d[:, 0]) * EXPO
        if N > 0:
            out.append((m * 1e3, NEV * float(sig) / N))
    return np.array(sorted(out)).T


fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw={'width_ratios': [1, 1.5]})
Eg = np.geomspace(0.005, 2, 200)
a1.loglog(Eg * 1e3, 2 * Eg / VMAX ** 2 / 1e3, color=INK, lw=1)
for name, g, c in (('Si', 1.11, MUTED), ('SrCd$_2$Sb$_2$', 0.63, GREEN), ('SrSn$_2$As$_2$ (model)', 0.045, ORANGE),
                   ('Eu$_5$In$_2$Sb$_6$', 0.060, RED)):
    m = 2 * g / VMAX ** 2 / 1e3
    off = (-10, -22) if 'SrSn' in name else (6, -10)
    a1.plot(g * 1e3, m, 'o', color=c, ms=5); a1.annotate(f'{name}\n{m:.0f} keV', (g * 1e3, m), xytext=off, textcoords='offset points',
                                                          fontsize=6.5, color=c, ha='left' if 'SrSn' not in name else 'right')
a1.set_xlabel('band gap $E_g$ (meV)'); a1.set_ylabel(r'lightest DM mass, $m_{\min}=2E_g/v_{\max}^2$ (keV)')
a1.set_title('(a) kinematic floor (their Fig. 1)', fontsize=7.5, loc='left')
si = ideal(f'{W}/ccd_trial/Si_light_lq_lowmass/rates_dE0.01')
sc = ideal(f'{W}/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits/pattern_lowdc_light_cascade_mc/rates_dE0.01')
sa = json.load(open(f'{ROOT}/data/calculations/srsn2as2_full_elf_reach.json'))
ms, ss = np.asarray(sa['masses']) / 1e3, np.asarray(sa['res']['full: kp + DFT RPA']['light']) * (NEV / 3) / EXPO
eu = np.array([[18.5, 1e-32], [20, 1e-34], [25, 3e-37], [30, 1e-37], [50, 2e-38], [100, 7.5e-39], [300, 1.6e-38], [1000, 5e-38],
               [3000, 2e-37], [10000, 8e-37]])          # read by eye off arXiv:2507.17782 Fig. 9 (approximate)
a2.loglog(si[0], si[1], color=MUTED, lw=1.6, label='Si (our chain, gap 1.11 eV)')
a2.loglog(sc[0], sc[1], color=GREEN, lw=1.8, label='SrCd$_2$Sb$_2$ (our chain, gap 0.63 eV)')
a2.loglog(ms, ss, color=ORANGE, lw=1.8, label='SrSn$_2$As$_2$ (our k$\\cdot$p+DFT, gap 45 meV)')
a2.loglog(eu[:, 0], eu[:, 1], color=RED, lw=1.4, ls='--', label='Eu$_5$In$_2$Sb$_6$ (SPLENDOR Fig. 9, read by eye; gap 60 meV)')
a2.set_xlim(10, 1e4); a2.set_ylim(1e-40, 1e-30)
a2.set_xlabel(r'$m_\chi$ (keV)'); a2.set_ylabel(r'$\bar\sigma_e$ 90% CL (cm$^2$)')
a2.set_title('(b) their Fig. 9 setting: light mediator, 1 g yr, no bkg, single e$^-$', fontsize=7.5, loc='left')
a2.legend(fontsize=6.3, loc='upper right')
for ax in (a1, a2):
    ax.grid(color=GRID, lw=0.5)
fig.tight_layout()
fig.savefig(f'{ROOT}/latex/figures/splendor_compare.pdf'); fig.savefig(f'{ROOT}/latex/figures/splendor_compare.png', dpi=170)
for n, (m, s) in (('Si', si), ('SrCd2Sb2', sc), ('SrSn2As2', (ms, ss))):
    print(n, 'lightest %.0f keV' % m[0], ' at 100 keV:', '%.2g' % np.exp(np.interp(np.log(100), np.log(m), np.log(s))) if m[0] <= 100 else '-',
          ' at 1 MeV: %.2g' % np.exp(np.interp(np.log(1000), np.log(m), np.log(s))))
