"""Figures for the LDM-models report (latex/ldm_report.tex): spectra and limits. Writes research/ldm_models/latex/figures/*.png.

Usage: python research/ldm_models/scripts/plot_models.py [--only spectra_idm,limits_idm,...]
"""
import argparse
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..')
sys.path.insert(0, ROOT)
from ldm import core, inelastic as I, higgs_portal as H, simp as S, overburden as O, absorption as AB     # noqa: E402

FIG = os.path.join(ROOT, 'latex', 'figures')
os.makedirs(FIG, exist_ok=True)
PAL = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#444444']
PREV = core.dmt_expand('~/work/ccd_build/src/data/previous_limits')
plt.rcParams.update({'font.size': 9, 'axes.linewidth': 0.6, 'lines.linewidth': 1.6, 'axes.grid': True, 'grid.alpha': 0.25,
                     'grid.linewidth': 0.5, 'legend.frameon': False, 'savefig.dpi': 200})


def load_limits():
    f = os.path.join(ROOT, 'results', 'limits.json')
    return json.load(open(f)) if os.path.exists(f) else {}


def prev(path, scale_x=1.0):
    rows = []
    for line in open(path):
        if not line.strip() or line[0] in '#m':
            continue
        p = line.replace(',', ' ').split()
        try:
            rows.append((float(p[0]) * scale_x, float(p[1])))
        except ValueError:
            pass
    a = np.array(rows)
    return a[:, 0], a[:, 1]


def curve(ax, d, **kw):
    m = np.array(d['mchi_MeV'], float)
    u = np.array([np.nan if x is None else x for x in d['UL']], float)
    return ax.plot(m, u, **kw)


def spectra_idm():
    r = core.si_response()
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
    ax = axs[0]
    for i, m in enumerate((0.03e6, 1e6, 100e6)):
        E, R = I.spectrum(r, m, -10.0)
        ax.plot(E, R / R.max(), color=PAL[i], label=f'$m_\\chi$ = {m / 1e6:g} MeV')
    ax.axvline(10, color='0.4', ls=':', lw=0.8)
    ax.set(xlabel='electron energy $\\omega$ [eV]', ylabel='d$R$/d$\\omega$ (peak = 1)', xlim=(0, 30),
           title='exothermic, $\\delta = -10$ eV')
    ax.legend(fontsize=7.5)
    ax = axs[1]
    m = 10e6
    for i, d in enumerate((0.0, -5.0, -20.0, 3.0)):
        E, R = I.spectrum(r, m, d)
        lab = 'elastic' if d == 0 else (f'$\\delta$ = {d:+g} eV')
        ax.semilogy(E, R, color=PAL[i], label=lab)
    ax.set(xlabel='electron energy $\\omega$ [eV]', ylabel='d$R$/d$\\omega$ [kg$^{-1}$yr$^{-1}$eV$^{-1}$] per cm$^2$', xlim=(0, 40),
           ylim=(1e37, 1e44), title='$m_\\chi$ = 10 MeV, same $\\bar\\sigma_e$')
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'idm_spectra.png'))


def limits_idm():
    L = load_limits()
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1), sharey=True)
    for ax, names, ttl in ((axs[0], ['idm_exo2', 'idm_exo5', 'idm_exo10', 'idm_exo20', 'idm_exo50'], 'exothermic ($\\chi_2 e\\to\\chi_1 e$)'),
                           (axs[1], ['idm_endo1', 'idm_endo3', 'idm_endo10'], 'endothermic ($\\chi_1 e\\to\\chi_2 e$)')):
        k = f'elastic_heavy|pattern_lowdc'
        if k in L:
            curve(ax, L[k], color='k', lw=1.2, label='elastic (this chain)')
        for i, n in enumerate(names):
            k = f'{n}|pattern_lowdc'
            if k in L:
                curve(ax, L[k], color=PAL[i], label=f"$|\\delta|$ = {n.split('exo')[-1].split('endo')[-1]} eV")
        x, y = prev(os.path.join(PREV, 'heavy_mediator', 'DAMIC-M_2025_QEDark_DMe_heavymediator.txt'))
        ax.plot(x, y, color='0.5', ls='--', lw=1.0, label='DAMIC-M 2025 (elastic)')
        ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', xlim=(1e-3, 1e3), ylim=(1e-46, 1e-26), title=ttl)
        ax.legend(fontsize=6.5, ncol=2, loc='upper right')
    axs[0].set_ylabel('$f\\,\\bar\\sigma_e$ [cm$^2$] (90% CL, 1 kg-yr projection)')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'idm_limits.png'))


def limits_hp():
    L = load_limits()
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1))
    ax = axs[0]
    for i, (k, lab) in enumerate((('hp_heavy', 'Migdal + nuclear + electron'), ('hp_migdal_only', 'Migdal only'))):
        if f'{k}|pattern_lowdc' in L:
            curve(ax, L[f'{k}|pattern_lowdc'], color=PAL[i], label=lab + ' (1 kg-yr)')
    x, y = prev(os.path.join(PREV, 'Migdal_heavy', 'DAMIC-M_2025_DMn-Migdal_heavymediator.txt'))
    ax.plot(x, y, color='0.5', ls='--', lw=1.0, label='DAMIC-M 2025 Migdal')
    ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', ylabel='$\\sigma_n$ [cm$^2$] (90% CL)', xlim=(1, 1e3),
           ylim=(1e-42, 1e-28), title='Higgs portal (heavy scalar)')
    ax.legend(fontsize=7)
    ax = axs[1]
    m = np.geomspace(1e6, 1e9, 60)
    for i, mphi in enumerate((10e6, 100e6, 1e9)):
        ax.loglog(m / 1e6, [H.sigma_e_over_sigma_n(x, mphi) for x in m], color=PAL[i], label=f'$m_\\phi$ = {mphi / 1e6:g} MeV')
    ax.set(xlabel='$m_\\chi$ [MeV]', ylabel='$\\bar\\sigma_e / \\sigma_n$', title='electron vs nucleon (Higgs portal)')
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'hp_limits.png'))


def spectra_hp():
    r = core.si_response()
    fig, ax = plt.subplots(figsize=(3.6, 2.9))
    for i, m in enumerate((30e6, 100e6, 1e9)):
        E, R = H.migdal_spectrum(r, m, 1e-38, dE=0.05)
        ax.semilogy(E, R, color=PAL[i], label=f'Migdal, {m / 1e6:g} MeV')
    En, Rn = H.nuclear_ee_spectrum(1e9, 1e-38)
    ax.semilogy(En, Rn, color=PAL[2], ls=':', label='nuclear recoil (ee), 1 GeV')
    ax.set(xlabel='energy [eV$_{ee}$]', ylabel='d$R$/d$E$ [kg$^{-1}$yr$^{-1}$eV$^{-1}$]', xlim=(0, 50), ylim=(1e-3, 1e4),
           title='$\\sigma_n = 10^{-38}$ cm$^2$')
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'hp_spectra.png'))


def limits_simp():
    L = load_limits()
    r = core.si_response()
    fig, ax = plt.subplots(figsize=(4.6, 3.3))
    m = np.geomspace(3e6, 260e6, 60)
    ax.fill_between(m / 1e6, S.sigma_elder(m), S.sigma_wimp(m), color=PAL[2], alpha=0.25, lw=0, label='SIMP band (ELDER .. freeze-out)')
    ax.plot(m / 1e6, S.sigma_elder(m), color=PAL[2], lw=1.0)
    k = 'elastic_heavy|pattern_lowdc'
    if k in L:
        curve(ax, L[k], color='k', label='Si 1 kg-yr projection (this chain)')
    x, y = prev(os.path.join(PREV, 'heavy_mediator', 'DAMIC-M_2025_QEDark_DMe_heavymediator.txt'))
    ax.plot(x, y, color='0.5', ls='--', lw=1.0, label='DAMIC-M 2025')
    mc = np.geomspace(1e6, 1e9, 13)
    ceil = [O.sigma_ceiling(r, x) for x in mc]
    ax.plot(mc / 1e6, ceil, color=PAL[1], label='overburden ceiling (Modane, CSDA)')
    ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', ylabel='$\\bar\\sigma_e$ [cm$^2$]', xlim=(0.5, 1e3), ylim=(1e-46, 1e-24),
           title='SIMP / ELDER (dark-photon portal, heavy mediator)')
    ax.legend(fontsize=6.5, loc='upper right')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'simp_limits.png'))


def limits_other():
    L = load_limits()
    fig, axs = plt.subplots(1, 3, figsize=(10.0, 3.0))
    ax = axs[2]
    for i, an in enumerate(('pattern_lowdc', 'ideal_ne2')):
        k = f'fabs|{an}'
        if k in L:
            d = L[k]
            curve(ax, dict(mchi_MeV=[m * 1e3 for m in d['mchi_MeV']], UL=d['UL']), color=PAL[i], ls='-' if i == 0 else '--',
                  label='CCDarkSens 1 kg-yr' if i == 0 else 'ideal, $n_e\\geq2$')
    ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [keV]', ylabel='$\\sigma_e$ [cm$^2$] (90% CL)', title='fermionic absorption $\\chi e\\to\\nu e$')
    ax.legend(fontsize=7)
    ax = axs[0]
    for i, (k, lab) in enumerate((('elastic_heavy', 'heavy mediator'), ('edm', 'electric dipole, $F\\propto 1/q$'))):
        if f'{k}|pattern_lowdc' in L:
            curve(ax, L[f'{k}|pattern_lowdc'], color=PAL[i], label=lab)
    x, y = prev(os.path.join(PREV, 'light_mediator', 'DAMIC-M_2025_QEDark_DMe_ulightmediator.txt'))
    ax.plot(x, y, color='0.5', ls='--', lw=1.0, label='DAMIC-M 2025 light mediator')
    ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', ylabel='$\\bar\\sigma_e$ [cm$^2$] (90% CL, 1 kg-yr)', xlim=(0.1, 1e3),
           ylim=(1e-44, 1e-30), title='DM-electron form factors')
    ax.legend(fontsize=7)
    ax = axs[1]
    m = np.geomspace(1.2, 60, 400)
    ax.loglog(m, AB.g_BL_from_kappa(AB.ideal_limit(AB.rate_vector, m)), color=PAL[0], label='B$-$L / L$_e$ vector: $g_e$')
    ax.loglog(m, AB.ideal_limit(AB.rate_pseudoscalar, m), color=PAL[1], label='ALP: $g_{aee}$')
    ax.set(xlabel='$m$ [eV]', ylabel='coupling (90% CL, ideal, 1 kg-yr)', title='absorption ($n_e\\geq 2$, no background)')
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'other_limits.png'))


PLOTS = dict(spectra_idm=spectra_idm, limits_idm=limits_idm, spectra_hp=spectra_hp, limits_hp=limits_hp, limits_simp=limits_simp,
             limits_other=limits_other)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--only', default='')
    a = ap.parse_args()
    for k, f in PLOTS.items():
        if not a.only or k in a.only.split(','):
            f()
            print('wrote', k)
