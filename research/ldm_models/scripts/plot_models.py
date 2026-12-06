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
from ldm import core, inelastic as I     # noqa: E402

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
        x, y = prev(os.path.join(PREV, 'heavy_mediator', 'DAMIC-M_2025_QEDark_DMe_heavymediator.txt'), 1e-6)
        ax.plot(x, y, color='0.5', ls='--', lw=1.0, label='DAMIC-M 2025 (elastic)')
        ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', xlim=(1e-3, 1e3), ylim=(1e-46, 1e-30), title=ttl)
        ax.legend(fontsize=7)
    axs[0].set_ylabel('$f\\,\\bar\\sigma_e$ [cm$^2$] (90% CL, 1 kg-yr projection)')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'idm_limits.png'))


PLOTS = dict(spectra_idm=spectra_idm, limits_idm=limits_idm)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--only', default='')
    a = ap.parse_args()
    for k, f in PLOTS.items():
        if not a.only or k in a.only.split(','):
            f()
            print('wrote', k)
