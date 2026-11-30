"""Figure for latex/yield_transport_report.tex: (a) Si electron-injection quantum yield, cascade vs Bauer & Ludeke 1994 and Alig 1980;
(b) Si second-pair probability: Lewis 2025 data, p100K, our cascade (vertical first pair) with and without the fitted surface escape
(p = 0.5); (c) Si limits with the measured (lewis2025) vs p100K yield table. Output: latex/figures/yield_report.png/.pdf"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from yield_si_diag import model, P2L, LE, SG
B = os.path.join(ROOT, 'data', 'benchmarks')
BLUE, ORANGE, GREEN, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#1baf7a', '#222222', '#6b6b6b', '#e4e4e0'
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.2))
b = json.load(open(os.path.join(B, 'yield_si_beem.json')))
q = json.load(open(os.path.join(B, 'si_yield_data.json')))['electron_injection_qy']
bl = np.array(q['BauerLudeke1994_BEEM']); al = np.array(q['Alig1980_model'])
ax[0].plot(bl[:, 0], bl[:, 1], '--', color=ORANGE, label='Bauer & Ludeke 1994 (BEEM)')
ax[0].plot(al[:, 0], al[:, 1], ':', color=MUTED, label='Alig et al. 1980 (model)')
ax[0].plot(b['E_eV'], b['models']['base']['qy'], 'o-', color=GREEN, ms=3, label='cascade (this work)')
ax[0].set_xlim(1.5, 7.5); ax[0].set_ylim(0, 1.8); ax[0].set_xlabel('injected electron kinetic energy (eV)'); ax[0].set_ylabel('pairs per electron')
ax[0].set_title('(a) electron injection', fontsize=8, loc='left')
E = np.round(np.arange(3.5, 8.01, 0.25), 3)
p0 = [float((model().pairs(e, 3000) == 2).mean()) for e in E]
pe = [float((model(escape=(0.5, 3.15, 4.6)).pairs(e, 3000) == 2).mean()) for e in E]
T = np.loadtxt(dmt_expand('~/work/ccd_build/src/data/p100K_table.csv'), delimiter=',')
p100 = np.interp(E, T[:, 0], T[:, 2] / np.maximum(T[:, 1:].sum(1), 1e-12))
ax[1].errorbar(LE, [P2L[e] for e in LE], yerr=[SG[e] for e in LE], fmt='o', color=BLUE, ms=4, label='Lewis 2025 (163-233 K)')
ax[1].plot(E, p100, '--', color=INK, lw=1, label='p100K (R-K 2020)')
ax[1].plot(E, p0, '-', color=GREEN, label='cascade, bulk')
ax[1].plot(E, pe, '-', color=GREEN, alpha=0.5, lw=2.5, label='cascade + surface escape p=0.5')
ax[1].set_xlim(3.5, 8); ax[1].set_ylim(0, 1); ax[1].set_xlabel('photon energy (eV)'); ax[1].set_ylabel('$p_2$')
ax[1].set_title('(b) photon second-pair probability', fontsize=8, loc='left')
I = os.path.join(B, 'integration')
for med, an, col in (('heavy', 'pattern', BLUE), ('light', 'ne20', ORANGE)):
    a = json.load(open(os.path.join(I, f'cpp_scan_Si_{med}_{an}_p100K_v2026-11-25.json')))['result']
    c = json.load(open(os.path.join(I, f'cpp_scan_Si_{med}_{an}_lewis2025_v2026-11-25.json')))['result']
    m = np.array(a['mchi_MeV']); r = np.array(c['sigma_UL_cm2']) / np.array(a['sigma_UL_cm2'])
    sel = (m > 0.5) & (m < 30)
    ax[2].semilogx(m[sel], r[sel], 'o-', ms=3, color=col, label=f'{med} mediator, {an}')
ax[2].axhline(1, color=MUTED, lw=0.8); ax[2].set_xlabel('$m_\\chi$ (MeV)'); ax[2].set_ylabel('limit (lewis2025) / limit (p100K)')
ax[2].set_title('(c) Si limits with the measured yield', fontsize=8, loc='left')
for a_ in ax:
    a_.grid(color=GRID, lw=0.5); a_.tick_params(labelsize=7); a_.legend(fontsize=6, frameon=False)
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(os.path.join(ROOT, 'latex', 'figures', f'yield_report.{ext}'), dpi=160)
print('ok')
