"""Figures for latex/dft_to_rates_walkthrough.tex: every stage of the chain for Si and SrCd2Sb2, drawn from the real pipeline outputs.

    python src/analysis/fig_walkthrough.py        -> latex/figures/W_*.png (+ data/benchmarks/walkthrough_numbers.json)

Inputs (all in the repository):
  Si        data/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5 (TB09, 8^3, RPA+LFE, scissor 1.11 eV, large-q tail)
            ionization table: CCDarkSens p100K (the standard Si yield, also used by the Si limits shown)
  SrCd2Sb2  data/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/SrCd2Sb2_tb09_k886_r2z_ecut100_lq.mrp.h5 (TB09, 8x8x6, scissor 0.63 eV)
            ionization table + DOS: data/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100_soc/ (same response settings, current cascade model)
  limits    data/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits.json, data/benchmarks/integration/cpp_scan_Si_gap111_<med>_pattern.json
Colours: categorical slot 1 (blue) = Si, slot 2 (orange) = SrCd2Sb2 everywhere; sequential maps are one hue (light -> dark).
"""
import glob
import json
import os
import sys

import numpy as np

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(R, 'src'))
import matplotlib                                           # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt                             # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm   # noqa: E402
from dmtargets import constants as C                        # noqa: E402
from dmtargets.halo import eta as eta_shm                   # noqa: E402
from dmtargets.material_response import MaterialResponse    # noqa: E402

FIG = os.path.join(R, 'latex', 'figures')
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET = '#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2'
INK, INK2, GRID = '#191919', '#666666', '#d9d9d9'
SEQ = LinearSegmentedColormap.from_list('seq_blue', ['#f4f8fd', '#bcd6f5', '#6aa6ea', '#257de0', '#1a5aa6', '#0d2f5c'])
SEQ_OR = LinearSegmentedColormap.from_list('seq_orange', ['#fdf6f2', '#f9cdb5', '#f69a6b', '#f47230', '#b84d18', '#6b2a0b'])
HBARC_EVA = 1973.269804
MASSES = [0.5, 1.0, 10.0, 100.0]                            # MeV
MCOL = [VIOLET, AQUA, YELLOW, MAGENTA]

plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6, 'axes.spines.top': False,
                     'axes.spines.right': False, 'legend.frameon': False, 'lines.linewidth': 2.0, 'savefig.dpi': 200,
                     'figure.dpi': 110, 'axes.titlesize': 10.5, 'axes.titleweight': 'bold'})

MAT = {
    'Si': dict(color=BLUE, cmap=SEQ,
               mrp=os.path.join(R, 'data/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5'),
               ion=[os.path.join(os.environ.get('CCD', os.path.expanduser('~/work/ccd_build/src')), 'data', 'p100K_table.csv')],  # standard Si yield (as the Si limits)
               dos=os.path.join(R, 'data/dmchain/Si/darkelf_recipe/dos_target_x.npz'),
               lim='data/benchmarks/integration/cpp_scan_Si_gap111_{med}_pattern.json', label='Si'),
    'SrCd2Sb2': dict(color=ORANGE, cmap=SEQ_OR,
                     mrp=os.path.join(R, 'data/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/SrCd2Sb2_tb09_k886_r2z_ecut100_lq.mrp.h5'),
                     ion=[os.path.join(R, 'data/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100_soc/ionization_table.csv')],
                     dos=os.path.join(R, 'data/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100_soc/dos_target_x.npz'),
                     lim='data/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits.json', label=r'SrCd$_2$Sb$_2$'),
}
NUM = {}


def save(fig, name):
    fig.savefig(os.path.join(FIG, name), bbox_inches='tight')
    plt.close(fig)
    print('wrote', name)


def vmax():
    return C.vE + C.vesc


# ------------------------------------------------------------------ rates
def dR_domega(mrp, mchi_eV, mediator, w):
    """Differential rate dR/domega (events / (kg yr eV)) for sigma_e = 1e-37 cm^2: Eq. (rate) of the walkthrough, done on a log-q grid."""
    elf = mrp.elf_fn()
    mu = mchi_eV * C.m_e / (mchi_eV + C.m_e)
    vm_ = vmax()
    out = np.zeros_like(w)
    for i, om in enumerate(w):
        if om > 0.5 * mchi_eV * vm_ ** 2:
            continue
        q = np.geomspace(om / vm_, 2 * mchi_eV * vm_, 600)
        vmin = om / q + q / (2 * mchi_eV)
        F2 = np.ones_like(q) if mediator == 'heavy' else (C.q0_ref / q) ** 4
        out[i] = np.trapezoid(q ** 3 * F2 * elf(q, np.full_like(q, om)) * eta_shm(vmin), q)
    rhoT = mrp.density_g_cm3 * C.gram / C.cm ** 3
    pref = C.rho_chi * 1e-37 * C.cm ** 2 / (mchi_eV * rhoT * mu ** 2 * 8 * np.pi ** 2 * C.alpha)
    return pref * out * C.kg * C.year


def load_pne(paths):
    for p in paths:
        if os.path.exists(p):
            d = np.loadtxt(p, delimiter=',')
            return d[:, 0], d[:, 1:], p
    return None, None, None


# ------------------------------------------------------------------ figures
def fig_halo():
    v = np.linspace(0, vmax() * 1.02, 400)
    from scipy.integrate import cumulative_trapezoid
    eta = eta_shm(v)
    # speed distribution F(v) = -v d(eta)/dv
    F = -v * np.gradient(eta, v)
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3))
    ax[0].plot(v * C.c_kms, F / np.trapezoid(F, v * C.c_kms), color=BLUE)
    ax[0].set_xlabel('DM speed in the lab, $v$ (km/s)'); ax[0].set_ylabel('$F(v)$ (1/(km/s))')
    ax[0].set_title('(a) Speed distribution (SHM, lab frame)')
    ax[0].axvline(vmax() * C.c_kms, color=INK2, ls=':', lw=1); ax[0].text(vmax() * C.c_kms, ax[0].get_ylim()[1] * 0.9, r' $v_{\max}$', color=INK2)
    ax[1].plot(v * C.c_kms, eta / C.c_kms, color=BLUE)
    ax[1].set_xlabel(r'minimum speed $v_{\min}$ (km/s)'); ax[1].set_ylabel(r'$\eta(v_{\min})$ (s/km)')
    ax[1].set_title(r'(b) Mean inverse speed above $v_{\min}$')
    fig.tight_layout(); save(fig, 'W_halo.png')


def fig_kinematics(m):
    mrp = MaterialResponse.load(MAT['Si']['mrp'])
    q, w, W = mrp.q_invA, mrp.omega_eV, mrp.elf
    sel = (q <= 8) & (q >= 0.05)
    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    pc = ax.pcolormesh(q[sel], w, W[sel].T, cmap=SEQ, norm=LogNorm(1e-4, 3), shading='auto', rasterized=True)
    cb = fig.colorbar(pc, ax=ax); cb.set_label(r'Si loss function $\mathcal{W}(q,\omega)=\mathrm{Im}[-1/\epsilon]$')
    qq = np.linspace(0.01, 8, 400)
    for mm, col in zip(MASSES, MCOL):
        mev = mm * 1e6
        Q = qq * HBARC_EVA
        wmax_ = Q * vmax() - Q ** 2 / (2 * mev)
        ax.plot(qq, wmax_, color=col, lw=2, label=f'$m_\\chi$ = {mm:g} MeV')
    ax.axhline(mrp.E_gap_eV, color=INK, ls='--', lw=1); ax.text(2.7, mrp.E_gap_eV * 0.82, r'$E_{\rm g}$ = 1.11 eV', color=INK, fontsize=9)
    ax.set_yscale('log'); ax.set_ylim(0.5, 60); ax.set_xlim(0.05, 8)
    ax.set_xlabel(r'momentum transfer $q$ (1/$\AA$)'); ax.set_ylabel(r'energy transfer $\omega$ (eV)')
    ax.set_title('Kinematically allowed region lies below each curve')
    ax.legend(loc='lower right', bbox_to_anchor=(1.0, 0.14), fontsize=8.5); ax.grid(False)
    save(fig, 'W_kinematics.png')


def fig_elf_maps():
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.0), sharey=True)
    for a, (k, M) in zip(ax, MAT.items()):
        mrp = MaterialResponse.load(M['mrp'])
        q, w, W = mrp.q_invA, mrp.omega_eV, mrp.elf
        sel = q <= 12
        pc = a.pcolormesh(q[sel], w, W[sel].T, cmap=M['cmap'], norm=LogNorm(1e-4, 3), shading='auto', rasterized=True)
        qdft = mrp.provenance.get('q_max_dft_invA') or 5.0
        a.axvline(5.0, color=INK, ls=':', lw=1.2)
        a.text(5.15, 45, 'DFT table | atomic\nimpulse-approx. tail', fontsize=8, color=INK)
        a.set_ylim(0, 60); a.set_xlim(0, 12)
        a.set_xlabel(r'$q$ (1/$\AA$)'); a.set_title(f'{M["label"]}: $E_g$ = {mrp.E_gap_eV:.2f} eV, $\\rho$ = {mrp.density_g_cm3:.2f} g/cm$^3$')
        a.grid(False)
        fig.colorbar(pc, ax=a, label=r'$\mathcal{W}(q,\omega)$')
    ax[0].set_ylabel(r'$\omega$ (eV)')
    fig.tight_layout(); save(fig, 'W_elf_maps.png')


def fig_elf_cuts():
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    for a, qq in zip(ax, (0.4, 2.0)):
        for k, M in MAT.items():
            mrp = MaterialResponse.load(M['mrp'])
            i = int(np.argmin(np.abs(mrp.q_invA - qq)))
            a.plot(mrp.omega_eV, mrp.elf[i], color=M['color'], label=f'{M["label"]} ($q$ = {mrp.q_invA[i]:.2f} 1/Å)')
            if qq == 0.4:
                pk = mrp.omega_eV[np.argmax(mrp.elf[i])]
                NUM[f'{k}_plasmon_eV_q0.4'] = float(pk)
        a.set_xlim(0, 40); a.set_xlabel(r'$\omega$ (eV)'); a.legend(fontsize=8.5)
        a.set_title(f'({"ab"[qq > 1]}) Loss function at $q\\approx{qq}$ 1/Å')
    ax[0].set_ylabel(r'$\mathcal{W}(q,\omega)$')
    fig.tight_layout(); save(fig, 'W_elf_cuts.png')


def fig_near_gap():
    fig, ax = plt.subplots(figsize=(6.2, 3.6))
    for k, M in MAT.items():
        mrp = MaterialResponse.load(M['mrp'])
        i = int(np.argmin(np.abs(mrp.q_invA - 0.4)))
        ax.semilogy(mrp.omega_eV, np.maximum(mrp.elf[i], 1e-9), color=M['color'], label=M['label'])
        ax.axvline(mrp.E_gap_eV, color=M['color'], ls='--', lw=1)
    ax.set_xlim(0, 6); ax.set_ylim(1e-6, 3); ax.set_xlabel(r'$\omega$ (eV)'); ax.set_ylabel(r'$\mathcal{W}(q\approx0.4/\AA,\omega)$')
    ax.set_title('Near the gap: where sub-MeV dark matter deposits its energy'); ax.legend()
    save(fig, 'W_elf_neargap.png')


def fig_integrand():
    mrp = MaterialResponse.load(MAT['SrCd2Sb2']['mrp'])
    elf = mrp.elf_fn()
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9))
    for a, (mm, med) in zip(ax, ((10.0, 'heavy'), (1.0, 'light'))):
        m = mm * 1e6
        qinv = np.geomspace(0.05, 12, 260); w = np.linspace(0.3, 40, 300)
        Q, Wg = np.meshgrid(qinv * HBARC_EVA, w, indexing='ij')
        vmin = Wg / Q + Q / (2 * m)
        F2 = 1.0 if med == 'heavy' else (C.q0_ref / Q) ** 4
        I = Q ** 4 * F2 * elf(Q, Wg) * eta_shm(vmin)          # q^3 F^2 W eta, times q for d(log q)
        I = I / I.max()
        pc = a.pcolormesh(qinv, w, I.T, cmap=SEQ_OR, norm=LogNorm(1e-3, 1), shading='auto', rasterized=True)
        a.set_xscale('log'); a.set_xlabel(r'$q$ (1/$\AA$)'); a.set_ylabel(r'$\omega$ (eV)'); a.grid(False)
        a.set_title(f'{"ab"[med == "light"]}) SrCd$_2$Sb$_2$, {mm:g} MeV, {med} mediator')
        fig.colorbar(pc, ax=a, label=r'$q^4|F_{\rm DM}|^2\mathcal{W}\eta$ (norm.)')
    fig.tight_layout(); save(fig, 'W_integrand.png')


def fig_spectra():
    fig, ax = plt.subplots(2, 2, figsize=(10.5, 7), sharex=True)
    w = np.concatenate([np.linspace(0.5, 3, 60), np.linspace(3.05, 50, 240)])
    for j, med in enumerate(('heavy', 'light')):
        for i, (k, M) in enumerate(MAT.items()):
            mrp = MaterialResponse.load(M['mrp'])
            a = ax[i, j]
            for mm, col in zip(MASSES, MCOL):
                r = dR_domega(mrp, mm * 1e6, med, w)
                if r.max() > 0:
                    a.semilogy(w, np.maximum(r, 1e-30), color=col, label=f'{mm:g} MeV')
                NUM[f'{k}_{med}_{mm:g}MeV_total_per_kgyr_sigma1e-37'] = float(np.trapezoid(r, w))
            a.set_xlim(0, 50); a.set_title(f'{M["label"]}, {med} mediator ($\\bar\\sigma_e=10^{{-37}}$ cm$^2$)')
            a.set_ylim(1e-3 if med == 'heavy' else 1e-2, None)
            if i == 1: a.set_xlabel(r'deposited energy $\omega$ (eV)')
            if j == 0: a.set_ylabel(r'$dR/d\omega$ (events / kg / yr / eV)')
            a.legend(fontsize=8)
    fig.tight_layout(); save(fig, 'W_spectra.png')


def fig_dos():
    fig, ax = plt.subplots(figsize=(6.5, 3.4))
    for k, M in MAT.items():
        if not os.path.exists(M['dos']):
            continue
        d = np.load(M['dos'])
        Eg = MaterialResponse.load(M['mrp']).E_gap_eV
        ax.plot(-d['Ev'], d['gv'] / d['volume_A3'], color=M['color'], label=M['label'])
        ax.plot(Eg + d['Ec'], d['gc'] / d['volume_A3'], color=M['color'])
        ax.axvspan(0, Eg, color=M['color'], alpha=0.08)
    ax.set_xlim(-12, 10); ax.set_xlabel(r'energy relative to the VBM (eV)'); ax.set_ylabel(r'DOS per spin (states / eV / $\AA^3$)')
    ax.set_title('Density of states used by the cascade (conduction band at the scissored gap)'); ax.legend()
    save(fig, 'W_dos.png')


def fig_pne():
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    for k, M in MAT.items():
        E, P, src = load_pne(M['ion'])
        if E is None:
            continue
        NUM[f'{k}_pne_source'] = os.path.relpath(src, R) if src.startswith(R) else src
        n = np.arange(1, P.shape[1] + 1)
        mean = (P * n).sum(1) / np.maximum(P.sum(1), 1e-12)
        var = (P * n ** 2).sum(1) / np.maximum(P.sum(1), 1e-12) - mean ** 2
        ok = E > 0.5
        ax[0].plot(E[ok], mean[ok], color=M['color'], label=M['label'])
        hi = E > 30
        eps = float(np.polyfit(mean[hi], E[hi], 1)[0]) if hi.sum() > 3 else np.nan
        fano = float(np.median(var[hi] / mean[hi])) if hi.sum() > 3 else np.nan
        NUM[f'{k}_eps_eV_from_table'] = eps; NUM[f'{k}_fano_from_table'] = fano
        ax[1].plot(E[ok], (var / np.maximum(mean, 1e-9))[ok], color=M['color'], label=M['label'])
        for nn, ls in ((1, '-'), (2, '--'), (3, ':')):
            ax[2].plot(E, P[:, nn - 1], color=M['color'], ls=ls, label=f'{M["label"]}, $n_e$={nn}')
    ax[0].set_xlabel(r'deposited energy $E$ (eV)'); ax[0].set_ylabel(r'$\langle n_e\rangle$'); ax[0].set_xlim(0, 50)
    ax[0].set_title(r'(a) Mean number of pairs'); ax[0].legend()
    ax[1].set_xlabel(r'$E$ (eV)'); ax[1].set_ylabel(r'Fano factor $\sigma^2/\langle n_e\rangle$'); ax[1].set_xlim(0, 50); ax[1].set_ylim(0, 0.5)
    ax[1].set_title('(b) Fluctuations'); ax[1].legend()
    ax[2].set_xlabel(r'$E$ (eV)'); ax[2].set_ylabel(r'$P(n_e\,|\,E)$'); ax[2].set_xlim(0, 15)
    ax[2].set_title('(c) Probability of 1, 2, 3 electrons'); ax[2].legend(fontsize=7.5, loc='upper left', bbox_to_anchor=(1.01, 1.0))
    fig.tight_layout(); save(fig, 'W_pne.png')


def fig_dRdn():
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6), sharey=True)
    w = np.linspace(0.05, 50, 1000)
    for a, (mm, med) in zip(ax, ((1.0, 'heavy'), (10.0, 'heavy'))):
        width = 0.38
        for i, (k, M) in enumerate(MAT.items()):
            mrp = MaterialResponse.load(M['mrp'])
            E, P, _ = load_pne(M['ion'])
            if E is None:
                continue
            r = dR_domega(mrp, mm * 1e6, med, w)
            Pw = np.array([np.interp(w, E, P[:, j], left=0, right=P[-1, j]) for j in range(P.shape[1])])
            Rn = np.trapezoid(r[None, :] * Pw, w, axis=1)[:10]
            NUM[f'{k}_{med}_{mm:g}MeV_Rn'] = Rn.tolist()
            a.bar(np.arange(1, 11) + (i - 0.5) * width, Rn, width=width * 0.92, color=M['color'], label=M['label'])
        a.set_yscale('log'); a.set_xlabel(r'number of electrons $n_e$'); a.set_xticks(range(1, 11))
        a.set_title(f'({"ab"[mm > 5]}) {mm:g} MeV, heavy mediator, $\\bar\\sigma_e=10^{{-37}}$ cm$^2$'); a.legend()
    ax[0].set_ylabel('events / kg / yr')
    fig.tight_layout(); save(fig, 'W_dRdn.png')


def fig_limits():
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9))
    lim = json.load(open(os.path.join(R, MAT['SrCd2Sb2']['lim'])))['limits']
    for a, med in zip(ax, ('heavy', 'light')):
        f = os.path.join(R, MAT['Si']['lim'].format(med=med))
        if os.path.exists(f):
            s = json.load(open(f))['result']
            m, y = np.array(s['mchi_MeV']), np.array(s['sigma_UL_cm2'])
            ok = y < 9e-27
            a.loglog(m[ok], y[ok], color=BLUE, label='Si')
        d = lim[f'pattern_lowdc|{med}|cascade_mc']
        m2, y2 = np.array(d['mchi_MeV']), np.array(d['sigma_UL_cm2'])
        ok = y2 < 1e-25
        a.loglog(m2[ok], y2[ok], color=ORANGE, label=r'SrCd$_2$Sb$_2$')
        band = [lim[f'pattern_lowdc|{med}|{v}']['sigma_UL_cm2'] for v in ('cascade_mc_alt_rk', 'cascade_mc_alt_const')]
        lo, hi = np.minimum(*np.array(band)), np.maximum(*np.array(band))
        okb = hi < 1e-25
        a.fill_between(m2[okb], lo[okb], hi[okb], color=ORANGE, alpha=0.15, lw=0, label='yield-model spread')
        a.set_xlabel(r'$m_\chi$ (MeV)'); a.set_ylabel(r'$\bar\sigma_e$ 90% CL (cm$^2$)')
        a.set_title(f'{"ab"[med == "light"]}) {med} mediator, 1 kg yr, pattern analysis'); a.legend()
        a.set_xlim(0.1, 1000)
    fig.tight_layout(); save(fig, 'W_limits.png')


def main():
    for fn in (fig_halo, lambda: fig_kinematics(None), fig_elf_maps, fig_elf_cuts, fig_near_gap, fig_integrand, fig_spectra, fig_dos,
               fig_pne, fig_dRdn, fig_limits):
        fn()
    json.dump(NUM, open(os.path.join(R, 'data', 'benchmarks', 'walkthrough_numbers.json'), 'w'), indent=1)
    print(json.dumps(NUM, indent=1)[:3000])


if __name__ == '__main__':
    main()
