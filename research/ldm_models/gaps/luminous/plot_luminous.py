"""One figure for the luminous-iDM gap study (reads results/luminous.json, writes luminous.png/.pdf next to it).
(a) sigma_e limits for delta = 10 eV, tau in the plateau (1 s) vs the direct endothermic electron-recoil limit from the same
    DAMIC-M data and the thermal target; dashed: the same with tau fixed by the largest allowed EM transition dipole (EWPT).
(b) lifetime dependence of the signal (m = 100 MeV, delta = 10 eV), with the dipole-limited lifetimes marked.
(c) self-consistent magnetic iDM: limit on the transition dipole vs the EWPT and LEP bounds.
Run: python -I research/ldm_models/gaps/luminous/plot_luminous.py"""
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt   # noqa: E402
import numpy as np   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
PAL = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#444444']
INK2 = '#666666'


def arr(x):
    return np.array([np.nan if v is None else v for v in x], float)


def main():
    J = json.load(open(os.path.join(HERE, 'results', 'luminous.json')))
    m = np.array(J['masses_MeV'])
    d10 = J['per_delta']['10']
    plt.rcParams.update({'font.size': 8, 'axes.edgecolor': INK2, 'axes.labelcolor': '#191919', 'xtick.color': INK2,
                         'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 4.4))

    ax = axs[0]
    ax.plot(m, arr(d10['sigma_UL_damicm']), color=PAL[0], lw=2, label='DAMIC-M 2025 data, luminous, $\\tau$ = 1 s')
    ax.plot(m, arr(d10['sigma_UL_sensei']), color=PAL[1], lw=2, label='SENSEI 2023 data, luminous, $\\tau$ = 1 s')
    ccd = d10.get('ccd_1kgyr', {})
    if 'UL_classical' in ccd:
        ax.plot(ccd['mchi_MeV'], arr(ccd['UL_classical']), color=PAL[6], lw=2, label='1 kg-yr projection, $\\tau$ = 1 s')
    ax.plot(m, arr(d10['sigma_UL_damicm_tauEWPT']), color=PAL[0], lw=1.5, ls='--',
            label=f"DAMIC-M, $\\tau$ = {d10['tau_EWPT_s']:.1e} s (EM dipole at EWPT bound)")
    E = J['direct_endo_damicm2025']
    ax.plot(E['masses_MeV'], arr(E['delta10']), color=PAL[7], lw=1.5, label='DAMIC-M, direct $\\chi_1 e\\to\\chi_2 e$ recoils')
    ax.plot(m, J['sigma_thermal'], color=PAL[2], lw=1.5, ls=':', label='thermal target (y $\\propto m^2$)')
    ax.set(xscale='log', yscale='log', xlim=(1, 1e3), ylim=(1e-50, 1e-34), xlabel='$m_\\chi$ [MeV]',
           ylabel='$\\bar\\sigma_e$ [cm$^2$] (90% CL)', title='(a) $\\delta$ = 10 eV: 3 e$^-$ line')
    ax.legend(fontsize=6, loc='upper center', bbox_to_anchor=(0.5, -0.2), frameon=False, ncol=1)

    ax = axs[1]
    T = J['tau_scan']
    ax.plot(T['tau_s'], T['geom'], color=PAL[0], lw=2)
    for i, d in enumerate(('6', '10', '20')):
        t = J['per_delta'][d]['tau_EWPT_s']
        ax.axvline(t, color=PAL[1 + i], lw=1.2, ls='--', label=f'shortest $\\tau$ allowed by EWPT, $\\delta$ = {d} eV')
    ax.set(xscale='log', yscale='log', xlim=(1e-9, 1e9), ylim=(1e-6, 2), xlabel='$\\chi_2$ lifetime $\\tau$ [s]',
           ylabel='decay rate in CCD / local production', title='(b) signal vs lifetime ($m_\\chi$ = 100 MeV)')
    ax.text(1e-8, 0.2, 'decays at the\nproduction point', fontsize=6.5, color=INK2)
    ax.text(1e-8, 1e-3, 'falls as 1/$\\tau$ once $v\\tau > R_E$', fontsize=6.5, color=INK2)
    ax.legend(fontsize=6, loc='upper center', bbox_to_anchor=(0.5, -0.2), frameon=False)

    ax = axs[2]
    for i, d in enumerate(('10', '14')):
        ax.plot(m, arr(J['per_delta'][d]['mu_UL_midm_damicm']), color=PAL[i], lw=2, label=f'DAMIC-M 2025, $\\delta$ = {d} eV')
    ax.axhline(J['mu_bounds_muB']['EWPT'], color=PAL[7], lw=1.2, ls='--')
    ax.text(1.2, J['mu_bounds_muB']['EWPT'] * 0.6, 'EWPT (allowed below)', fontsize=6.5, color=INK2)
    ax.axhline(J['mu_bounds_muB']['LEP'], color=PAL[7], lw=1.2, ls=':')
    ax.text(60, J['mu_bounds_muB']['LEP'] * 1.15, 'LEP mono-photon', fontsize=6.5, color=INK2)
    ax.set(xscale='log', yscale='log', xlim=(1, 1e3), ylim=(1e-7, 1e-3), xlabel='$m_\\chi$ [MeV]',
           ylabel='transition dipole $\\mu_\\chi$ [$\\mu_B$] (90% CL)', title='(c) magnetic iDM: dipole limit')
    ax.legend(fontsize=6, loc='upper center', bbox_to_anchor=(0.5, -0.2), frameon=False)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(HERE, f'luminous.{ext}'), dpi=200)


if __name__ == '__main__':
    main()
