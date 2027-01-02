"""One figure per gap topic (scalar_abs, hp_fluct, temperature) from the results JSON files. Run: python -I gaps/plot_gaps.py [topic ...]"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
C = ['#257de0', '#f47230', '#00b894', '#f2a600']          # categorical slots 1-4 (fixed order)
GREY = '#7a7a7a'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
                     'grid.color': '#e6e6e6', 'grid.linewidth': 0.6, 'lines.linewidth': 2})


def nn(x, y):
    p = [(a, b) for a, b in zip(x, y) if b]
    return (np.array([a for a, _ in p]), np.array([b for _, b in p])) if p else (np.array([]), np.array([]))


def scalar_abs():
    d = json.load(open(os.path.join(HERE, 'scalar_abs', 'scalar_abs.json')))
    m, L = d['m_eV'], d['limits']['default']
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.plot(*nn(m, L['damicm2025']), color=C[0], label='DAMIC-M 2025 data (1.26 kg-day)')
    ax.plot(*nn(m, L['sensei_snolab2023']), color=C[1], label='SENSEI@SNOLAB 2023 data')
    p = d.get('projection_pattern_lowdc_p100K')
    if p:
        ax.plot(*nn(p['m_eV'], p['g_e_UL_classical']), color=C[2], label='1 kg-yr projection (CCDarkSens, classical)')
    for k, ls, lab in (('red_giant', '--', 'red giants'), ('white_dwarf', ':', 'white dwarfs')):
        g = d['stellar'][k]['g_e']
        ax.axhline(g, color=GREY, ls=ls, lw=1.2)
        ax.text(45, g * 1.12, lab, color='#333333', ha='right', va='bottom', fontsize=9)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(3.4, 50); ax.set_ylim(5e-17, 3e-12)
    ax.set_xticks([4, 5, 7, 10, 20, 30, 50]); ax.set_xticklabels(['4', '5', '7', '10', '20', '30', '50']); ax.minorticks_off()
    ax.set_xlabel(r'$m_\phi$ [eV]'); ax.set_ylabel(r'$g_e$ (90% CL upper limit)')
    ax.set_title(r'Scalar DM absorption in Si, $g_e\,\phi\,\bar e e$ (EXCEED-DM rate)', fontsize=10)
    ax.legend(frameon=False, fontsize=8.5, loc='upper right')
    fig.tight_layout(); fig.savefig(os.path.join(HERE, 'scalar_abs', 'scalar_abs.png'), dpi=160)


def hp_fluct():
    d = json.load(open(os.path.join(HERE, 'hp_fluct', 'hp_fluct.json')))
    m, L = np.array(d['masses_GeV']), d['limits']
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.plot(*nn(m, L['default_hp']), color=C[0], label='report default: no yield fluctuation (NQ-like)')
    ax.plot(*nn(m, L['qf_binomial']), color=C[1], label='binomial partition (DS-50 QF-like)')
    ax.plot(*nn(m, L['fano_impact']), color=C[2], label='IMPACT Fano model (central F)')
    ax.plot(*nn(m, L['fano1_cut']), color=C[3], label='Poisson, zero yield < 0.1 keVnr')
    ds = json.load(open(os.path.join(HERE, 'hp_fluct', 'ds50_qf_nq.json')))['curves']
    ax.plot(ds['NQ']['m_GeV'], ds['NQ']['sigma_cm2'], color=GREY, lw=1.2, label='DarkSide-50 2023 NQ / QF (dashed)')
    ax.plot(ds['QF']['m_GeV'], ds['QF']['sigma_cm2'], color=GREY, lw=1.2, ls='--')
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(0.2, 5); ax.set_ylim(1e-43, 1e-35)
    ax.set_xticks([0.2, 0.3, 0.5, 1, 2, 3, 5]); ax.set_xticklabels(['0.2', '0.3', '0.5', '1', '2', '3', '5']); ax.minorticks_off()
    ax.set_xlabel(r'$m_\chi$ [GeV]'); ax.set_ylabel(r'$\sigma_n$ [cm$^2$] (90% CL)')
    ax.set_title('Higgs portal, DAMIC-M 2025 data: Migdal + nuclear recoils', fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc='upper right')
    fig.tight_layout(); fig.savefig(os.path.join(HERE, 'hp_fluct', 'hp_fluct.png'), dpi=160)


def temperature():
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    lab = {'heavy': 'heavy mediator', 'idm_exo10': r'inelastic, $\delta=-10$ eV', 'edm': 'electric dipole'}
    for i, mod in enumerate(('heavy', 'idm_exo10', 'edm')):
        d = json.load(open(os.path.join(HERE, 'temperature', f'temperature_{mod}.json')))
        m = d['masses_MeV']
        ax.plot(*nn(m, d['ratio']['qcd2_to_130K']['damicm2025']), color=C[i], label=lab[mod])
        ax.plot(*nn(m, d['ratio']['varshni_0to130K']['damicm2025']), color=C[i], ls=':', lw=1.5)
    ax.axhline(1.0, color=GREY, lw=0.8)
    ax.text(700, 0.955, 'solid: +60 meV (QCDark2 gap 1.10 eV to $E_g$(130 K) = 1.16 eV)\n'
            'dotted: $-10$ meV (Varshni, 0 K to 130 K)\nwiggles of ~0.5 % are toy-MC noise', ha='right', fontsize=8.5, color='#333333')
    ax.set_xscale('log'); ax.set_ylim(0.93, 1.1)
    ax.set_xlabel(r'$m_\chi$ [MeV]'); ax.set_ylabel('DAMIC-M 2025 limit: shifted / default')
    ax.set_title('Band-gap temperature shift (rigid scissor of the QCDark2 loss function)', fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc='upper right')
    fig.tight_layout(); fig.savefig(os.path.join(HERE, 'temperature', 'temperature.png'), dpi=160)


if __name__ == '__main__':
    for t in (sys.argv[1:] or ['scalar_abs', 'temperature']):   # hp_fluct: inputs are not public
        globals()[t]()
