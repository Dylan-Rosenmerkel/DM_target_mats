"""One-page summary of the halo-millicharge module (silicon, 1 kg yr) -> results/millicharge_summary.png

  (a) Q limits, MCPs = all of the DM            (b) Q limits, irreducible frozen-in background
  (c) the same limits as sigma_e (ultralight-mediator convention) vs published results
  (d) in-medium screening: screened vs unscreened spectrum (DarkELF Si GPAW eps with local fields)
  (e) massless vs massive dark photon: total rate vs m_A' (propagator [q^2/(q^2+m_A'^2)]^2)
  (f) which statements hold for a true millicharge / massless dark photon vs a light massive dark photon
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..')
sys.path.insert(0, ROOT)
from mcp.abundance import Q_relic
from mcp.rates import sigma_e_equivalent, response_from_arrays, total_rate, dRdomega, energy_grid, load_response
from mcp.constants import HBARC_EV_A
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

R = json.load(open(os.path.join(ROOT, 'results', 'limits.json')))
LM = dmt_expand('~/work/ccd_build/src/data/previous_limits/light_mediator')
SI = dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
DELF = dmt_expand('~/work/ref/DarkELF/data/Si/Si_gpaw_withLFE.dat')
BLUE, RED, GREY, BLACK, PURPLE = '#1f5fbf', '#d62728', '#bbbbbb', '#222222', '#7b3fbf'


def pub(f):
    rows = []
    for l in open(os.path.join(LM, f)):
        l = l.replace(',', ' ').split()
        try:
            rows.append((float(l[0]), float(l[1])))
        except (ValueError, IndexError):
            pass
    a = np.array(sorted(rows)); return a[:, 0], a[:, 1]


def q_of_sigma(m, s):
    return np.sqrt(s / np.array([sigma_e_equivalent(1.0, x * 1e6) for x in m]))


mm = np.geomspace(0.01, 1000, 40); qr = np.array([Q_relic(x * 1e6) for x in mm])
qr_at = lambda m: np.exp(np.interp(np.log(m), np.log(mm), np.log(qr)))
stellar = lambda m: 2e-14 * np.exp(m * 1e3 / 8.6)          # approximate red-giant/HB bound (Vogel & Redondo 2014)
LAB = {'pattern_lowdc': 'pattern analysis', 'ne20_dc1e3': '$n_e$=1-20, $10^{-3}$ e$^-$/pix/day'}

fig, ax = plt.subplots(2, 3, figsize=(14.0, 9.0))
ax = ax.ravel()

# (a), (b): Q plane
for i, mode in enumerate(('all_dm', 'freeze_in')):
    a = ax[i]
    a.loglog(mm[mm <= 300], qr[mm <= 300], color=BLACK, lw=1.3, label='freeze-in relic line (computed here)')
    a.loglog(mm[mm >= 300], qr[mm >= 300], color=BLACK, lw=0.8, ls=':')
    ms = np.geomspace(0.01, 0.06, 20); a.fill_between(ms, stellar(ms), 1e-14, color=GREY, alpha=0.5, lw=0, label='stellar cooling (approx.)')
    for k, v in R.items():
        t, an, md, var = (k.split('|') + ['cascade_mc'])[:4]
        if md != mode or t != 'Si' or var != 'cascade_mc':
            continue
        m, q = np.array(v['mchi_MeV']), np.array(v['Q_UL']); ok = q < 0.9e-6
        if mode == 'freeze_in':
            ok &= q < qr_at(m)
        a.loglog(m[ok], q[ok], color=BLUE, ls='-' if an == 'pattern_lowdc' else '--', lw=2 if an == 'pattern_lowdc' else 1.2,
                 label=f'this work, Si 1 kg yr, {LAB[an]}')
    if mode == 'all_dm':
        for f, lab, ls in (('DAMIC-M_2025_QEDark_DMe_ulightmediator.txt', 'DAMIC-M 2025 (published, unscreened)', '-'),
                           ('damic-m_1kgyear_mike.csv', 'DAMIC-M 1 kg yr projection (published)', ':')):
            m, s = pub(f); a.loglog(m, q_of_sigma(m, s), color=RED, ls=ls, lw=1.1, label=lab)
    a.set_xlim(0.01, 1000); a.set_ylim(1e-14, 1e-6); a.set_xlabel('$m_\\chi$ (MeV)'); a.set_ylabel('$Q$ 90% CL upper limit')
    a.set_title('(a) Charge limit: MCPs are all of the DM' if mode == 'all_dm'
                else '(b) Charge limit: irreducible frozen-in background\n     abundance $f=(Q/Q_{\\rm relic})^2$, rate $\\propto Q^4$', fontsize=8.5, loc='left')
    a.grid(color='#e4e4e0', lw=0.5); a.legend(fontsize=6.2, frameon=False, loc='upper right')

# (c): sigma_e plane
a = ax[2]
m, s = pub('direct_detection_envelope.csv'); a.fill_between(m, s, 1e-25, color='#dddddd', lw=0, label='published ultralight-mediator limits')
m3 = np.geomspace(0.3, 300, 40)
a.loglog(m3, [sigma_e_equivalent(Q_relic(x * 1e6), x * 1e6) for x in m3], color=BLACK, lw=1.3, label='freeze-in relic target')
m, s = pub('DAMIC-M_2025_QEDark_DMe_ulightmediator.txt'); a.loglog(m, s, color=RED, lw=1.2, label='DAMIC-M 2025 (published)')
m, s = pub('damic-m_1kgyear_mike.csv'); a.loglog(m, s, color=RED, lw=1.0, ls=':', label='DAMIC-M 1 kg yr proj. (published)')
for an in ('pattern_lowdc', 'ne20_dc1e3'):
    v = R[f'Si|{an}|all_dm|cascade_mc']; m, q = np.array(v['mchi_MeV']), np.array(v['Q_UL']); ok = q < 0.9e-6
    a.loglog(m[ok], [sigma_e_equivalent(x, y * 1e6) for x, y in zip(q[ok], m[ok])], color=BLUE,
             ls='-' if an == 'pattern_lowdc' else '--', lw=2 if an == 'pattern_lowdc' else 1.2, label=f'this work, {LAB[an]}')
a.set_xlim(0.3, 1000); a.set_ylim(1e-46, 1e-28); a.set_xlabel('$m_\\chi$ (MeV)'); a.set_ylabel('$\\bar\\sigma_e$ (cm$^2$)')
a.set_title('(c) Same limits as a cross section: $\\bar\\sigma_e=16\\pi\\alpha^2Q^2\\mu_{\\chi e}^2/(\\alpha m_e)^4$\n'
            '     published "ultralight mediator" = halo MCP', fontsize=8.5, loc='left')
a.grid(color='#e4e4e0', lw=0.5); a.legend(fontsize=6.2, frameon=False, loc='upper right')

# (d): screening
d = np.loadtxt(DELF, skiprows=1).reshape(-1, 96, 4); q, w = d[:, 0, 1], d[0, :, 0]; e = d[:, :, 2] + 1j * d[:, :, 3]; k = q > 0
S = response_from_arrays(q[k] / HBARC_EV_A, w, np.imag(-1 / e[k]), 1.11, 2.329)
U = response_from_arrays(q[k] / HBARC_EV_A, w, e[k].imag, 1.11, 2.329)
a = ax[3]
for mx, c in ((1.0, PURPLE), (10.0, BLUE)):
    E = energy_grid(S, mx * 1e6, 0.05, Emax=40)
    a.semilogy(E, dRdomega(S, E, mx * 1e6, Q=1e-12), color=c, lw=1.8, label=f'$m_\\chi$={mx:g} MeV, screened Im[$-1/\\epsilon$] (this work)')
    a.semilogy(E, dRdomega(U, E, mx * 1e6, Q=1e-12), color=c, lw=1.0, ls='--', label=f'$m_\\chi$={mx:g} MeV, unscreened Im $\\epsilon$ (QEdark-like)')
ratios = {mx: total_rate(U, mx * 1e6, dE=0.05) / total_rate(S, mx * 1e6, dE=0.05) for mx in (0.5, 1, 3, 10, 100)}
a.text(0.97, 0.55, 'unscreened / screened total rate\n' + '\n'.join(f'{mx:g} MeV: {r:.1f}x' for mx, r in ratios.items()),
       transform=a.transAxes, ha='right', va='top', fontsize=7, bbox=dict(boxstyle='round', fc='white', ec='#cccccc', lw=0.5))
a.set_xlim(0, 40); a.set_ylim(1e-3, 1e4); a.set_xlabel('deposited energy $\\omega$ (eV)'); a.set_ylabel('d$R$/d$\\omega$ (events / kg / yr / eV), $Q=10^{-12}$')
a.set_title('(d) Screening by the Si electrons cuts the rate 2.5-19x\n     (published limits omit it, so are too strong by 1.6-4.4x in $Q$)', fontsize=8.5, loc='left')
a.grid(color='#e4e4e0', lw=0.5); a.legend(fontsize=6.0, frameon=False, loc='upper right')

# (e): massless vs massive dark photon
a = ax[4]
Si = load_response(SI)
mA = np.geomspace(1, 1e6, 37)
for mx, c in ((1.0, PURPLE), (10.0, BLUE), (100.0, '#2a9d8f')):
    R0 = total_rate(Si, mx * 1e6, dE=0.05)
    r = np.array([total_rate(Si, mx * 1e6, dE=0.05, m_med_eV=x) for x in mA]) / R0
    a.loglog(mA, r, color=c, lw=1.8, label=f'$m_\\chi$ = {mx:g} MeV')
a.axvspan(1, 300, color='#e8f1e4', lw=0)
a.axvline(3.73e3, color='#888888', lw=0.8, ls=':'); a.text(3.9e3, 2e-7, '$q_{\\rm typ}\\approx\\alpha m_e$ = 3.7 keV', fontsize=7, color='#555555', rotation=90)
a.text(2, 1e-3, '$m_{A\'}\\ll$ keV:\nidentical to\nmillicharge $Q=\\kappa g_\\chi/e$', fontsize=7.5, color='#2d6a2d')
a.text(1.2e5, 0.5, 'heavy-mediator\nlimit, rate $\\propto m_{A\'}^{-4}$', fontsize=7, color='#555555', ha='center')
a.set_xlim(1, 1e6); a.set_ylim(1e-8, 3); a.set_xlabel("dark-photon mass $m_{A'}$ (eV)"); a.set_ylabel("rate$(m_{A'})$ / rate(massless)")
a.set_title("(e) Massive dark photon: same rate as a millicharge\n     while $m_{A'}\\ll q\\sim$ keV, suppressed above", fontsize=8.5, loc='left')
a.grid(color='#e4e4e0', lw=0.5); a.legend(fontsize=6.5, frameon=False, loc='lower left')

# (f): what holds where
a = ax[5]; a.axis('off')
rows = [('', 'true millicharge /\nmassless dark photon', "light massive\ndark photon ($m_{A'}\\ll$ keV)"),
        ('What carries Q', 'electric charge $Q$\n(after field\nredefinition)', 'no electric charge;\nonly effective\n$Q=\\kappa g_\\chi/e$'),
        ('CCD rate, screening,\nlimits (a), (c), (d)', 'yes', "yes (q$\\gg m_{A'}$)"),
        ('Freeze-in relic line,\nfrozen-in limit (b)', 'yes (photon-mediated\nproduction)', 'not directly: production\ndepends on $m_{A\'}$'),
        ('Stellar cooling', 'yes (plasmon decay)', "modified (in-medium\nmixing suppression)"),
        ('Galactic B fields,\nSN shocks', 'act on the halo\n(open caveat)', 'no long-range force\nbeyond $1/m_{A\'}$')]
y = 0.97
for j, (h, c1, c2) in enumerate(rows):
    wgt = 'bold' if j == 0 else 'normal'
    T = dict(fontsize=7.4, va='top', transform=a.transAxes)
    a.text(0.0, y, h, weight='bold', **T); a.text(0.32, y, c1, weight=wgt, **T); a.text(0.65, y, c2, weight=wgt, **T)
    y -= 0.15
    if j < len(rows) - 1: a.plot([0, 1], [y + 0.02, y + 0.02], color='#dddddd', lw=0.6, transform=a.transAxes)
a.text(0.0, 0.0, 'The CCD measures $\\kappa g_\\chi$ (or $Q$) only through the scattering rate:\n'
       'the two scenarios differ in production and astrophysics,\nnot in the detector signal.', fontsize=7.6, style='italic', va='bottom', transform=a.transAxes)
a.set_title('(f) True millicharge vs dark-photon mediator', fontsize=8.5, loc='left')

fig.suptitle('Halo millicharged dark matter in silicon Skipper-CCDs: summary (1 kg yr, CCDarkSens detector chain, screened rates)',
             fontsize=11, x=0.01, y=0.985, ha='left')
fig.subplots_adjust(left=0.06, right=0.99, top=0.90, bottom=0.06, wspace=0.28, hspace=0.42); fig.savefig(os.path.join(ROOT, 'results', 'millicharge_summary.png'), dpi=160)
print({k: round(v, 2) for k, v in ratios.items()})
