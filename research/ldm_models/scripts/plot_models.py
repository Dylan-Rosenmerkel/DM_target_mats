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
from ldm import core, inelastic as I, higgs_portal as H, absorption as AB     # noqa: E402
from ldm import migdal_phonon as MP, fermionic_absorption as FA, eft as EFT                                                                     # noqa: E402

FIG = os.path.join(ROOT, 'latex', 'figures')
os.makedirs(FIG, exist_ok=True)
AN = 'pattern_lowdc@p100K'   # headline: CCDarkSens default Si ionization (p100K); cascade_mc is for materials without one
PAL = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#444444']
PREV = os.path.join(core.CCDARKSENS_ROOT, 'data', 'previous_limits')
BBN_MEV = 0.4        # BBN alone excludes any thermal relic in equilibrium with e/gamma below 0.4 MeV (Sabti et al. 1910.01649, Tab. II)
CMB_DIRAC_MEV = 7.8  # BBN + Planck (N_eff), electrophilic Dirac fermion: 7.8-10.9 MeV depending on nuclear rates (1910.01649 Tab. II,
                     # 2107.11232 Tab. 1); 7.8 = the weakest. Pseudo-Dirac (iDM), Higgs-portal and dipole benchmarks are Dirac-like.
EXT = os.path.join(ROOT, 'data', 'ext_limits')   # digitised / downloaded existing limits, provenance in each file header
B_L_TAU_S = 150e9 * 3.156e7   # B-L / L_e vector lifetime bound: tau(V -> nu nu) > 150 Gyr (Planck/DES-type decaying-DM bound)
RG_GAEE = 1.6e-13    # red-giant tip bound g_aee < 1.6e-13 (95% CL), Capozzi & Raffelt 2007.03694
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


def ext(name, sx=1.0, sy=1.0, cols=(0, 1)):
    """Existing limit from data/ext_limits (or a CCDarkSens previous_limits path), sorted in mass, scaled."""
    p = name if os.path.isabs(name) else os.path.join(EXT, name)
    rows = []
    for line in open(p):
        q = line.replace(',', ' ').split()
        try:
            rows.append((float(q[cols[0]]) * sx, float(q[cols[1]]) * sy))
        except (ValueError, IndexError):
            pass
    a = np.array(sorted(rows))
    return a[:, 0], a[:, 1]


def sensei_models():
    f = os.path.join(ROOT, 'audit', 'sensei_models.json')
    return json.load(open(f)) if os.path.exists(f) else None


def sensei_curve(ax, key, **kw):
    S = sensei_models()
    if S and key in S['snolab2023']:
        u = np.array([np.nan if x is None else x for x in S['snolab2023'][key]], float)
        ax.plot(S['masses_MeV'], u, **kw)


HP_EXISTING = (   # same quantity: SI DM-nucleon sigma_n, heavy mediator (file, mass scale to MeV, sigma scale); CCDarkSens previous_limits
    ('SENSEI-Migdal.dat', 1, 1e-35), ('DAMIC-M_2025_DMn-Migdal_heavymediator.txt', 1, 1), ('XENON1T-Migdal.dat', 1, 1e-39),
    ('Darkside-Migdal.dat', 1, 1e-39), ('Pandax_Migdal_2023.csv', 1e3, 1), ('CRESST2019-2024.txt', 1e3, 1), ('TESSERACT2025.txt', 1e3, 1))


def hp_envelope(g):
    g = np.asarray(g, float)
    env = np.full_like(g, np.inf)
    for f, sx, sy in HP_EXISTING:
        x, y = ext(os.path.join(PREV, 'Migdal_heavy', f), sx, sy)
        v = np.exp(np.interp(np.log(g), np.log(x), np.log(y), left=np.inf, right=np.inf))
        env = np.minimum(env, v)
    return env


def curve(ax, d, **kw):
    m = np.array(d['mchi_MeV'], float)
    u = np.array([np.nan if x is None else x for x in d['UL']], float)
    return ax.plot(m, u, **kw)


def spectra_idm():
    r = core.default_response()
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


def bbn(ax, xlo=1e-3, cmb=CMB_DIRAC_MEV, label=True):
    """Where a *thermal* relic coupled to electrons is excluded (it constrains the DM's origin, not the detector reach):
    dense hatch: BBN alone, any particle type (< 0.4 MeV); light grey: BBN + Planck N_eff for a Dirac-like fermion (< cmb MeV)."""
    lo = max(xlo, ax.get_xlim()[0])
    if cmb:
        ax.axvspan(lo, cmb, color='0.92', lw=0, zorder=0)
    if lo < BBN_MEV:
        ax.axvspan(lo, BBN_MEV, facecolor='none', hatch='////', edgecolor='0.6', lw=0.0, zorder=0)
    if label:
        txt = 'thermal relic excluded\n(BBN + CMB)' if cmb else 'thermal relic excluded (BBN)'
        x = np.sqrt(lo * (cmb or BBN_MEV))
        ax.text(x, 0.5, txt, transform=ax.get_xaxis_transform(), rotation=90, ha='center', va='center', fontsize=6, color='0.25',
                bbox=dict(facecolor='white', edgecolor='none', pad=1.0, alpha=0.85))


def damicm_models():
    f = os.path.join(ROOT, 'audit', 'damicm2025_models.json')
    return json.load(open(f))['models'] if os.path.exists(f) else {}


def limits_idm():
    """Inelastic DM projections only (no other model on the plot)."""
    L = load_limits()
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True)
    for ax, names, ttl in ((axs[0], ['idm_exo2', 'idm_exo5', 'idm_exo10', 'idm_exo20', 'idm_exo50'], 'exothermic: $\\chi_2 e\\to\\chi_1 e$'),
                           (axs[1], ['idm_endo1', 'idm_endo3', 'idm_endo10'], 'endothermic: $\\chi_1 e\\to\\chi_2 e$')):
        for i, n in enumerate(names):
            k = f'{n}|{AN}'
            if k in L:
                curve(ax, L[k], color=PAL[i], label=f"$|\\delta|$ = {n.split('exo')[-1].split('endo')[-1]} eV")
        ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', xlim=(1e-3, 1e3), ylim=(1e-47, 1e-36), title=ttl)
        bbn(ax)
        ax.legend(fontsize=7, loc='upper right')
    axs[0].set_ylabel('$f\\,\\bar\\sigma_e$ [cm$^2$]  (90% CL, 1 kg-yr)')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'idm_limits.png'))


def f_star(m_eV, delta_eV, pref, alpha_D=0.5, ratio=3.0):
    """Excited fraction of thermal pseudo-Dirac DM for eV splittings, Baryakhtar et al. 2006.13918 Eq. 3.5 ('few x 1e-4' -> pref),
    capped at 1/2."""
    f = pref * (m_eV / 1e8) ** 3.5 * (alpha_D / 0.5) ** -2 * (delta_eV / 1e3) ** -1 * (ratio / 3.0) ** 4
    return np.minimum(f, 0.5)


def sigma_thermal(m_eV):
    """sigma_e for the iDM coannihilation target y ~ 1e-10 (m/100 MeV)^2 (Baryakhtar et al.), sigma_e = 16 pi alpha mu^2 y / m^4."""
    mu = m_eV * core.ME / (m_eV + core.ME)
    y = 1e-10 * (m_eV / 1e8) ** 2
    return 16 * np.pi * core.ALPHA * mu ** 2 * y / m_eV ** 4 * core.HBARC_EV_CM ** 2


def idm_data():
    """Exothermic iDM: 1 kg-yr projection vs the limit on the same model from the published DAMIC-M 2025 data (this work)."""
    L = load_limits()
    jf = os.path.join(ROOT, 'audit', 'idm_damicm2025.json')
    J = json.load(open(jf)) if os.path.exists(jf) else None
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.8), sharey=True)
    for ax, d in zip(axs, (5, 10, 20)):
        k = f'idm_exo{d}|{AN}'
        if k in L:
            curve(ax, L[k], color='k', lw=1.6, label='1 kg-yr projection')
        if J and f'{-float(d):+g}' in J['limits']:
            u = np.array([np.nan if x is None else x for x in J['limits'][f'{-float(d):+g}']], float)
            ax.plot(J['masses_MeV'], u, color=PAL[1], lw=1.4, label='DAMIC-M 2025 data (this work)')
        sensei_curve(ax, f'idm_exo{d}', color=PAL[0], lw=1.0, ls='--', label='SENSEI 2023 data (this work)')
        ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', xlim=(1e-3, 1e3), ylim=(1e-46, 1e-34), title=f'$\\delta = -{d}$ eV')
        bbn(ax)
    axs[0].set_ylabel('$f\\,\\bar\\sigma_e$ [cm$^2$]  (90% CL)')
    axs[2].legend(fontsize=6, loc='upper right')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'idm_data.png'))


def idm_coupling():
    """Thermal pseudo-Dirac DM in coupling space, y = eps^2 alpha_D (m/m_A')^4, m_A' = 3 m, alpha_D = 0.5. A limit on f*sigma_e becomes
    y_UL = (f sigma_e)_UL / (f_* sigma_e/y) with f_* from Baryakhtar et al. Eq. 3.5 (prefactor 1-5e-4: the bands). Thermal target
    y ~ 1e-10 (m/100 MeV)^2. Grey: thermal relic excluded by BBN + Planck."""
    L = load_limits()
    jf = os.path.join(ROOT, 'audit', 'idm_damicm2025.json')
    J = json.load(open(jf)) if os.path.exists(jf) else None
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9), sharey=True)
    mm = np.geomspace(1e6, 1e9, 80)
    for ax, d in zip(axs, (5, 10, 20)):
        def yband(m_MeV, ul, **kw):
            m = np.array(m_MeV, float) * 1e6
            u = np.array([np.nan if x is None else x for x in ul], float)
            sel = m >= 1e6
            m, u = m[sel], u[sel]
            per_y = sigma_thermal(m) / (1e-10 * (m / 1e8) ** 2)
            hi, lo = u / (f_star(m, d, 1e-4) * per_y), u / (f_star(m, d, 5e-4) * per_y)
            ax.fill_between(m / 1e6, lo, hi, lw=0, alpha=0.3, color=kw['color'])
            ax.plot(m / 1e6, np.sqrt(lo * hi), lw=1.3, **kw)
        k = f'idm_exo{d}|{AN}'
        if k in L:
            yband(L[k]['mchi_MeV'], L[k]['UL'], color='k', label='1 kg-yr projection')
        if J:
            yband(J['masses_MeV'], J['limits'][f'{-float(d):+g}'], color=PAL[1], label='DAMIC-M 2025 data')
        ax.plot(mm / 1e6, 1e-10 * (mm / 1e8) ** 2, color=PAL[2], lw=1.6, label='thermal target')
        ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', xlim=(1, 1e3), ylim=(1e-14, 1e-2), title=f'$\\delta = -{d}$ eV')
        bbn(ax, xlo=1.0)
    axs[0].set_ylabel('$y=\\epsilon^2\\alpha_D(m_\\chi/m_{A\'})^4$  (90% CL)')
    axs[2].legend(fontsize=6, loc='upper left')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'idm_coupling.png'))


def idm_coupling_boltz():
    """As idm_coupling but with f from the Boltzmann solution (audit/idm_fraction.json, ldm/idm_boltzmann.py) instead of the
    Eq. 3.5 scaling band, and with the exposure scan (1, 3, 10 kg-yr pattern analysis). Masses restricted to the 5 MeV - 1 GeV
    Boltzmann grid. Dotted: 1 kg-yr with alpha_D = 0.1."""
    jf = os.path.join(ROOT, 'audit', 'idm_fraction.json')
    if not os.path.exists(jf):
        return
    R = json.load(open(jf))['runs']
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9), sharey=True)
    mm = np.geomspace(5e6, 1e9, 80)
    sty = [('projection_pattern_lowdc', dict(color='k', lw=1.5, label='1 kg-yr')),
           ('projection_pattern_lowdc_3kgyr', dict(color='k', lw=1.0, ls='--', label='3 kg-yr')),
           ('projection_pattern_lowdc_10kgyr', dict(color='k', lw=0.8, ls='-.', label='10 kg-yr')),
           ('damicm2025', dict(color=PAL[1], lw=1.3, label='DAMIC-M 2025 data'))]
    for ax, d in zip(axs, (5, 10, 20)):
        for aD, ls in ((0.5, None), (0.1, ':')):
            r = R.get(f'aD{aD}_d{d:g}', {})
            for key, kw in sty:
                if key not in r or (aD == 0.1 and key != 'projection_pattern_lowdc'):
                    continue
                m = np.array(r[key]['mchi_MeV'], float)
                q = np.array([np.nan if x is None else x for x in r[key]['y_over_thermal']], float)
                kw = dict(kw)
                if aD == 0.1:
                    kw.update(ls=ls, lw=1.0, color=PAL[0], label='1 kg-yr, $\\alpha_D=0.1$')
                ax.plot(m, q * 1e-10 * (m / 100) ** 2, **kw)
        ax.plot(mm / 1e6, 1e-10 * (mm / 1e8) ** 2, color=PAL[2], lw=1.6, label='thermal target')
        ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', xlim=(5, 1e3), ylim=(1e-14, 1e-4), title=f'$\\delta = -{d}$ eV')
        bbn(ax, xlo=5.0)
    axs[0].set_ylabel('$y=\\epsilon^2\\alpha_D(m_\\chi/m_{A\'})^4$  (90% CL)')
    axs[2].legend(fontsize=6, loc='lower right')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'idm_coupling_boltz.png'))


def limits_hp():
    """Left: the Higgs-portal projection, the limit on the same model from the DAMIC-M 2025 data (this work), and DAMIC-M's own Migdal
    limit, which is a limit on the same sigma_n (spin-independent, heavy mediator, A^2 coherence). Right: every systematic variant
    as a ratio to the headline, instead of as extra curves."""
    L = load_limits()
    D = damicm_models()
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.2))
    ax = axs[0]
    head = L.get(f'hp_heavy_phonon_qmeas|{AN}')
    if head:
        curve(ax, head, color='k', lw=1.8, label='1 kg-yr projection')
    if 'hp' in D:
        curve(ax, D['hp'], color=PAL[1], lw=1.0, ls=':', label='DAMIC-M 2025 data, IMPACT yield (extrapolated)')
    g = np.geomspace(0.3, 1e3, 400)
    ax.fill_between(g, hp_envelope(g), 1e-27, color='#c9daf0', alpha=0.75, lw=0, zorder=1,
                    label='excluded: SENSEI, DAMIC-M, XENON1T, DarkSide-50,\nPandaX-4T (Migdal); CRESST-III (nuclear recoils)')
    x, y = prev(os.path.join(PREV, 'Migdal_heavy', 'DAMIC-M_2025_DMn-Migdal_heavymediator.txt'))
    ax.plot(x, y, color='0.45', ls='--', lw=1.0, label='DAMIC-M 2025 published (Migdal only)')
    x, y = ext('ds50_2025_qf_points.csv', 1e3)
    ax.plot(x, y, 'v-', color=PAL[6], ms=3, lw=1.0, label='DarkSide-50 2025\n(with quenching fluctuations)')
    ax.axvline(800, color='0.6', ls=':', lw=0.8)
    ax.text(20, 3e-29, 'Migdal effect', fontsize=7, color='0.35', ha='center')
    ax.text(890, 3e-29, 'nuclear\nrecoils', fontsize=7, color='0.35', ha='center', va='center')
    ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', ylabel='$\\sigma_n$ [cm$^2$]  (90% CL)', xlim=(0.3, 1e3),
           ylim=(1e-44, 1e-27), title='Higgs portal (heavy scalar)')
    bbn(ax, xlo=0.3)
    h0, l0 = ax.get_legend_handles_labels()
    ax = axs[1]
    if head:
        def logi(d):                            # log-log interpolator of a curve (grids differ: adaptive masses)
            m = np.array(d['mchi_MeV'], float); u = np.array([np.nan if x is None else x for x in d['UL']], float)
            ok = np.isfinite(u) & (u > 0)
            return lambda x: np.where((x >= m[ok].min()) & (x <= m[ok].max()),
                                      np.exp(np.interp(np.log(x), np.log(m[ok]), np.log(u[ok]))), np.nan) if ok.sum() > 1 else np.nan * x
        hi = logi(head)

        def ratio(d, ref=None):
            m = np.array(d['mchi_MeV'], float)
            u = np.array([np.nan if x is None else x for x in d['UL']], float)
            return m, u / (ref or hi)(m)
        mig = L.get(f'hp_migdal_phonon|{AN}')
        migref = logi(mig) if mig else None
        for k, lab, kw, ref in ((f'hp_heavy_phonon|{AN}', 'Lindhard yield', dict(color=PAL[0]), None),
                                (f'hp_migdal_only|{AN}', 'impulse-approx. Migdal (vs phonon-aware)', dict(color=PAL[2]), migref),
                                ('hp_heavy_phonon_qmeas|pattern_lowdc', 'cascade ionisation model', dict(color=PAL[4]), None),
                                (f'hp_heavy_phonon_qmeas|{AN}_classical', 'classical CL$_{s+b}$ statistics', dict(color='0.4', ls='--'), None)):
            if k in L:
                m, u = ratio(L[k], ref)
                ax.plot(m, u, label=lab, lw=1.2, **kw)
        ax.axhline(1, color='k', lw=0.8)
        ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', ylabel='limit / headline  (>1: weaker)', xlim=(0.3, 1e3), ylim=(0.03, 30),
               title='what moves the projection')
        ax.legend(fontsize=6, loc='upper left')
    fig.legend(h0, l0, fontsize=6.5, loc='lower center', ncol=2, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.22, 1, 1))
    fig.savefig(os.path.join(FIG, 'hp_limits.png'))


def spectra_hp():
    r = core.default_response()
    fig, ax = plt.subplots(figsize=(3.6, 2.9))
    sf = MP.LatticeSF()
    for i, m in enumerate((3e6, 30e6, 1e9)):
        E, R = MP.spectrum(r, m, 1e-38, dE=0.05, sf=sf)
        ax.semilogy(E, R, color=PAL[i], label=f'Migdal (phonon), {m / 1e6:g} MeV')
        E, R = H.migdal_spectrum(r, m, 1e-38, dE=0.05)
        if len(E) and R.max() > 0:
            ax.semilogy(E, R, color=PAL[i], ls=':', lw=0.9)
    En, Rn = H.nuclear_ee_spectrum(1e9, 1e-38)
    ax.semilogy(En, Rn, color=PAL[2], ls=':', label='nuclear recoil (ee), 1 GeV')
    ax.set(xlabel='energy [eV$_{ee}$]', ylabel='d$R$/d$E$ [kg$^{-1}$yr$^{-1}$eV$^{-1}$]', xlim=(0, 50), ylim=(1e-3, 1e4),
           title='$\\sigma_n = 10^{-38}$ cm$^2$')
    ax.legend(fontsize=6, title='dotted: impulse approx. ($E_N\\geq4\\bar\\omega_{ph}$)', title_fontsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'hp_spectra.png'))


def limits_edm():
    """Electric-dipole DM. Left: spectral shape at 10 MeV for the three form factors (heavy, dipole, ultralight). Right: projection
    and the limit from the DAMIC-M 2025 data on the same model (this work)."""
    L = load_limits()
    D = damicm_models()
    r = core.default_response()
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
    ax = axs[0]
    for i, (lab, w) in enumerate((('heavy mediator, $F=1$', None), ('electric dipole, $|F|^2=(\\alpha m_e/q)^2$', lambda q: (core.Q0 / q) ** 2),
                                  ('ultralight mediator, $|F|^2=(\\alpha m_e/q)^4$', lambda q: (core.Q0 / q) ** 4))):
        E, R = core.spectrum(r, 10e6, **({} if w is None else dict(extra_q_weight=w)))
        ax.semilogy(E, R / np.trapezoid(R, E), color=PAL[i], label=lab)
    ax.set(xlabel='electron energy $\\omega$ [eV]', ylabel='d$R$/d$\\omega$ (unit area)', xlim=(0, 30), ylim=(1e-4, 1),
           title='$m_\\chi$ = 10 MeV')
    ax.legend(fontsize=6.5)
    ax = axs[1]
    if f'edm|{AN}' in L:
        curve(ax, L[f'edm|{AN}'], color='k', lw=1.8, label='1 kg-yr projection')
    if 'edm' in D:
        curve(ax, D['edm'], color=PAL[1], lw=1.4, label='DAMIC-M 2025 data, same model (this work)')
    sensei_curve(ax, 'edm', color=PAL[0], lw=1.0, ls='--', label='SENSEI 2023 data, same model (this work)')
    ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', ylabel='$\\bar\\sigma_e$ [cm$^2$]  (90% CL)', xlim=(0.3, 1e3),
           ylim=(1e-43, 1e-30), title='electric-dipole DM')
    bbn(ax, xlo=0.3)
    ax.legend(fontsize=6.5, loc='upper right')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'edm_limits.png'))


def eft_lit():
    out = {}
    for line in open(os.path.join(EXT, 'eft_literature.csv')):
        if line.startswith('#') or not line.strip():
            continue
        mo, src, m, v = line.strip().split(',')
        out.setdefault((mo, src), []).append((float(m), float(v)))
    return out


def limits_eft():
    """Magnetic-dipole (g/Lambda) and anapole (g/Lambda^2) DM: 1 kg-yr projection (sigma_e-bar limit converted with ldm/eft.py), limits
    from the DAMIC-M 2025 and SENSEI 2023 data (this work, audit/eft_models.py), and existing limits read off published figures."""
    L = load_limits()
    J = json.load(open(os.path.join(ROOT, 'audit', 'eft_models.json')))
    lit = eft_lit()
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3))
    for ax, (mo, key, sc, ylab, yl) in zip(axs, (('magnetic_dipole', 'mdm', 1e9, '$g/\\Lambda$ [GeV$^{-1}$]  (90% CL)', (1e-7, 1e-2)),
                                                 ('anapole', 'anapole', 1e18, '$g/\\Lambda^2$ [GeV$^{-2}$]  (90% CL)', (1e-3, 1e3)))):
        d = L.get(f'{key}|{AN}')
        if d:
            mm = [m for m, u in zip(d['mchi_MeV'], d['UL']) if u]
            gg = [EFT.coupling_from_sigma(mo, u, m * 1e6) * sc for m, u in zip(d['mchi_MeV'], d['UL']) if u]
            ax.plot(mm, gg, color='k', lw=1.8, label='1 kg-yr projection')
        for exp, col, ls, lab in (('damicm2025', PAL[1], '-', 'DAMIC-M 2025 data (this work)'),
                                  ('snolab2023', PAL[0], '--', 'SENSEI 2023 data (this work)')):
            row = J['limits'][f'{mo}|qedark|{exp}']
            ms, c = row.get('mchi_MeV', J.get('masses_MeV')), row['coupling']
            pts = [(m, g * sc) for m, g in zip(ms, c) if g]
            ax.plot(*zip(*pts), color=col, ls=ls, lw=1.4 if ls == '-' else 1.0, label=lab)
        for src, mk, col, lab in (('xenon10_catena', 'o', PAL[7], 'XENON10'), ('xenon1t_catena', 's', PAL[7], 'XENON1T'),
                                  ('pandax4t_liang', 'D', PAL[7], 'PandaX-4T'), ('minos_catena', 'v', PAL[0], 'SENSEI@MINOS')):
            if (mo, src) in lit:
                ax.plot(*zip(*lit[(mo, src)]), ls='none', marker=mk, ms=4, color=col, mfc='none' if src != 'minos_catena' else col,
                        label=lab + ' (published)')
        if mo == 'magnetic_dipole':
            ax.plot(*zip(*lit[(mo, 'cmb_chu')]), color=PAL[5], lw=1.0, ls='-.', label='CMB (symmetric DM)')
        else:
            m = np.geomspace(1, 1000, 20)
            ax.plot(m, 0.1 * (10 / m), color=PAL[5], lw=1.0, ls='-.', label='thermal freeze-out')
        ax.set(xscale='log', yscale='log', xlabel='$m_\\chi$ [MeV]', ylabel=ylab, xlim=(0.5, 1e3), ylim=yl,
               title='magnetic-dipole DM' if mo == 'magnetic_dipole' else 'anapole DM')
    h, l = axs[0].get_legend_handles_labels()
    h1, l1 = axs[1].get_legend_handles_labels()
    for hh, ll in zip(h1, l1):
        if ll not in l:
            h.append(hh); l.append(ll)
    fig.legend(h, l, loc='lower center', ncol=3, fontsize=6.5)
    fig.tight_layout(rect=(0, 0.15, 1, 1))
    fig.savefig(os.path.join(FIG, 'eft_limits.png'))


def limits_abs():
    """Bosonic absorption through the full chain. Left: vector coupled to the electron current (dark photon, B-L, L_e), coupling
    g_e = e kappa; DAMIC-M's published dark-photon limit is a limit on the same coupling. Right: ALP, g_aee."""
    L = load_limits()
    D = damicm_models()
    E = np.sqrt(4 * np.pi * core.ALPHA)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.8))
    ax = axs[0]
    k = f'vec_abs|{AN}'
    if k in L:
        d = L[k]
        ax.loglog(np.array(d['mchi_MeV']) * 1e6, [np.nan if u is None else E * np.sqrt(u) for u in d['UL']], color='k', lw=1.8,
                  label='1 kg-yr projection')
    x, y = prev(os.path.join(PREV, 'dark_photon', 'DAMIC-M_2025_DAMICmodel_HP.txt'))
    ax.loglog(x, E * y, color='0.45', ls='--', lw=1.0, label='DAMIC-M 2025 published')
    dp = os.path.join(PREV, 'dark_photon')
    x, y = ext(os.path.join(dp, 'SENSEI_limit_HP.csv'), 1, 1e-15)   # file in units of 1e-15 (checked against our recast of the 2023 data)
    ax.loglog(x, E * y, color=PAL[0], lw=1.0, label='SENSEI 2023')
    x, y = ext(os.path.join(dp, 'SCDMS_HP2024.txt'))
    ax.loglog(x, E * y, color=PAL[4], lw=1.0, label='SuperCDMS HVeV')
    x, y = ext(os.path.join(dp, 'dark_photon_xenonnt_hp_bracket.csv'), 1e3, 1, cols=(0, 2))
    ax.loglog(x, E * y, color=PAL[6], lw=1.0, label='XENONnT (weaker edge)')
    x, y = ext(os.path.join(dp, 'dark_photon_stellar_limits_combined.csv'), 1e3, 1, cols=(1, 2))
    ax.loglog(x, E * y, color=PAL[2], lw=1.0, ls='-.', label='stellar (dark photon only)')
    m = np.geomspace(1.5, 50, 50)
    ax.loglog(m, np.sqrt(24 * np.pi / (3 * m * B_L_TAU_S / 6.582e-16)), color=PAL[3], lw=1.0, ls=':',
              label='B$-$L: lifetime > 150 Gyr')
    ax.set(xlabel='$m$ [eV]', ylabel='$g_e = e\\,\\kappa$  (90% CL)', xlim=(1.5, 50), ylim=(1e-18, 1e-11),
           title='vector DM: dark photon, B$-$L, L$_e$')
    ax.legend(fontsize=6, loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=2)
    ax = axs[1]
    k = f'alp_abs|{AN}'
    if k in L:
        d = L[k]
        ax.loglog(np.array(d['mchi_MeV']) * 1e6, [np.nan if u is None else np.sqrt(u) for u in d['UL']], color='k', lw=1.8,
                  label='1 kg-yr projection')
    if 'alp' in D:
        ax.loglog(np.array(D['alp']['mchi_MeV']) * 1e6, [np.nan if u is None else u for u in D['alp']['UL']], color=PAL[1], lw=1.4,
                  label='DAMIC-M 2025 data (this work)')
    for f, lab, kw in (('hvev_r4_alp.csv', 'SuperCDMS HVeV R4', dict(color=PAL[4])),
                       ('xenonnt2025_alp.csv', 'XENONnT 2025', dict(color=PAL[6])),
                       ('axionlimits_AxionElectron/XENON_2024_Combined.txt', 'XENON combined', dict(color=PAL[6], ls='--')),
                       ('axionlimits_AxionElectron/SuperCDMS.txt', None, dict(color=PAL[4]))):
        x, y = ext(f)
        ax.loglog(x, y, lw=1.0, label=lab, **kw)
    if RG_GAEE:
        ax.axhline(RG_GAEE, color=PAL[2], lw=1.0, ls='-.', label='red-giant tip bound (95% CL)')
    ax.set(xlabel='$m_a$ [eV]', ylabel='$g_{aee}$  (90% CL)', xlim=(1.5, 50), ylim=(1e-14, 1e-9), title='axion-like particle DM')
    ax.legend(fontsize=6, loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=2)
    from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter
    for a in axs:
        a.xaxis.set_minor_formatter(NullFormatter())
        a.xaxis.set_major_locator(FixedLocator([2, 5, 10, 20, 50])); a.xaxis.set_major_formatter(FixedFormatter(['2', '5', '10', '20', '50']))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'abs_limits.png'))


def limits_fabs():
    """Fermionic absorption. Left: deposited-energy spectra (the plasmon shapes them below ~5 keV). Right: projection and the limit
    from the DAMIC-M 2025 data (this work)."""
    L = load_limits()
    D = damicm_models()
    r = core.default_response()
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
    ax = axs[0]
    for i, m in enumerate((1.5e3, 2.5e3, 5e3)):
        E, R = FA.spectrum(r, m)
        ax.plot(E, R / R.max(), color=PAL[i], label=f'$m_\\chi$ = {m / 1e3:g} keV  ($m_\\chi^2/2m_e$ = {m * m / 2 / core.ME:.0f} eV)')
    ax.axvspan(16, 18, color='0.9', lw=0)
    ax.text(17, 0.12, 'plasmon', fontsize=6.5, ha='center', color='0.35', rotation=90)
    ax.set(xlabel='electron energy $\\omega$ [eV]', ylabel='d$R$/d$\\omega$ (peak = 1)', xlim=(0, 50), ylim=(0, 1.12),
           title='$\\chi e\\to\\nu e$ in silicon')
    ax.legend(fontsize=6, loc='upper left')
    ax = axs[1]
    for k, lab, kw in ((f'fabs|{AN}', '1 kg-yr projection', dict(color='k', lw=1.8)),):
        if k in L:
            d = L[k]
            ax.loglog(np.array(d['mchi_MeV']) * 1e3, [np.nan if u is None else u for u in d['UL']], label=lab, **kw)
    if 'fabs' in D:
        ax.loglog(np.array(D['fabs']['mchi_MeV']) * 1e3, [np.nan if u is None else u for u in D['fabs']['UL']], color=PAL[1], lw=1.4,
                  label='DAMIC-M 2025 data (this work)')
    x, y = ext('cdex10_fabs_vector.csv')
    ax.loglog(x, y, color=PAL[0], lw=1.0, label='CDEX-10 (90% CL)')
    x, y = ext('fabs_overproduction.csv')
    ax.loglog(x, y, color=PAL[3], lw=1.0, ls=':', label='above: overproduced if UV freeze-in')
    ax.set(xlabel='$m_\\chi$ [keV]', ylabel='$\\sigma_e$ [cm$^2$]  (90% CL)', xlim=(1.1, 21), title='fermionic absorption')
    ax.legend(fontsize=6.5, loc='upper right')
    from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.xaxis.set_major_locator(FixedLocator([1.2, 2, 5, 10, 20])); ax.xaxis.set_major_formatter(FixedFormatter(['1.2', '2', '5', '10', '20']))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'fabs_limits.png'))


def si_response():
    """The near-gap, large-momentum Si loss function: QCDark2 (default) vs the GPAW package's impulse-approximation tail, with a step at
    the gap and with the calibrated final-state onset; right: Migdal weight relative to QCDark2."""
    qc, st, on = core.qcdark2_response(), core.si_response(), core.package_response()
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
    ax = axs[0]
    w = np.linspace(1.0, 30.0, 400)
    for i, k in enumerate((6.0, 15.0)):
        kk = np.full_like(w, k * core.HBARC_EV_A)
        ax.semilogy(w, qc['table'](kk, w), color=PAL[i], lw=1.6, label=f'QCDark2, $k$ = {k:g} /\u00c5')
        ax.semilogy(w, st['table'](kk, w), color=PAL[i], lw=0.9, ls='--', label='tail, step at the gap')
        ax.semilogy(w, on['table'](kk, w), color=PAL[i], lw=0.9, ls=':', label='tail with onset')
    ax.set(xlabel='$\\omega$ [eV]', ylabel='$\\mathcal{W}(k,\\omega)$', xlim=(1, 30), ylim=(1e-8, 1e-1),
           title='large-momentum loss function')
    ax.legend(fontsize=6, ncol=2)
    ax = axs[1]
    d = json.load(open(os.path.join(ROOT, '..', '..', 'data', 'benchmarks', 'large_q_onset_calibration.json')))['si_validation']
    om = [r['omega'] for r in d['migdal_weight']]
    ax.semilogy(om, [r['step'] for r in d['migdal_weight']], 'o--', color=PAL[1], ms=3, lw=0.9, label='GPAW + step tail')
    ax.semilogy(om, [r['onset'] for r in d['migdal_weight']], 's:', color=PAL[2], ms=3, lw=0.9, label='GPAW + onset tail')
    ax.axhline(1, color='k', lw=0.8)
    ax.set(xlabel='$\\omega$ [eV]', ylabel='Migdal weight / QCDark2', xlim=(1, 13), ylim=(0.3, 20), title='Migdal weight vs QCDark2')
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'si_response.png'))


PLOTS = dict(idm_data=idm_data, idm_coupling=idm_coupling, idm_coupling_boltz=idm_coupling_boltz, si_response=si_response, spectra_idm=spectra_idm, limits_idm=limits_idm, spectra_hp=spectra_hp, limits_hp=limits_hp,
             limits_edm=limits_edm, limits_eft=limits_eft, limits_abs=limits_abs, limits_fabs=limits_fabs)

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--only', default='')
    a = ap.parse_args()
    for k, f in PLOTS.items():
        if not a.only or k in a.only.split(','):
            f()
            print('wrote', k)
