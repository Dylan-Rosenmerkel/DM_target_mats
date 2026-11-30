"""Figure: halo-MCP limits from this module (screened, first principles, CCDarkSens 1 kg yr) vs the freeze-in relic line (computed
here) and published-limit recasts (DAMIC-M 2025 / 1 kg yr projection via sigma_e(Q), unscreened QEdark). -> results/millicharge_limits.png"""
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
from mcp.rates import sigma_e_equivalent
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open(os.path.join(ROOT, 'results', 'limits.json')))
LM = dmt_expand('~/work/ccd_build/src/data/previous_limits/light_mediator')


def pub(f):
    rows = []
    for l in open(os.path.join(LM, f)):
        l = l.replace(',', ' ').split()
        try:
            rows.append((float(l[0]), float(l[1])))
        except (ValueError, IndexError):
            pass
    a = np.array(sorted(rows)); m = a[:, 0]
    return m, np.sqrt(a[:, 1] / np.array([sigma_e_equivalent(1.0, x * 1e6) for x in m]))


mm = np.geomspace(0.01, 1000, 40); qr = np.array([Q_relic(x * 1e6) for x in mm])
OK_RELIC = mm <= 300                     # tau and hadronic freeze-in channels not included: Q_relic ~2x high at 1 GeV (review 2026-11-03)
qr_at = lambda m: np.exp(np.interp(np.log(m), np.log(mm), np.log(qr)))
stellar = lambda m: 2e-14 * np.exp(m * 1e3 / 8.6)  # red-giant/HB plasmon-decay bound, approximate shape (Vogel & Redondo 2014; Dvorkin+ 2019)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.4), sharey=True)
C = {'Si': '#6b6b6b', 'SrSn2Sb2': '#7b3fbf'}
for i, mode in enumerate(('all_dm', 'freeze_in')):
    a = ax[i]
    a.loglog(mm[OK_RELIC], qr[OK_RELIC], color='#222222', lw=1.2, label='freeze-in relic line (this module)')
    a.loglog(mm[~OK_RELIC | (mm >= 300)], qr[~OK_RELIC | (mm >= 300)], color='#222222', lw=0.8, ls=':')
    ms = np.geomspace(0.01, 0.06, 20)
    a.fill_between(ms, stellar(ms), 1e-14, color='#bbbbbb', alpha=0.5, lw=0, label='stellar cooling (approx.)')
    band = {}
    for k, v in R.items():
        t, an, md, var = (k.split('|') + ['cascade_mc'])[:4]
        if md != mode:
            continue
        m, q = np.array(v['mchi_MeV']), np.array(v['Q_UL'])
        ok = q < 0.9e-6
        if mode == 'freeze_in':
            ok &= q < qr_at(m)                 # above Q_relic the population would overproduce DM (f capped at 1): not a freeze-in limit
        if var != 'cascade_mc':
            band.setdefault((t, an), []).append((m[ok], q[ok]))
            continue
        a.loglog(m[ok], q[ok], color=C[t], ls='-' if an == 'pattern_lowdc' else '--', lw=1.8 if an == 'pattern_lowdc' else 1.1,
                 label=f"{t.replace('2', '$_2$')} 1 kg yr, {'pattern' if an == 'pattern_lowdc' else '$n_e$=1-20'} (screened)")
    for (t, an), curves in band.items():
        for m, q in curves:
            a.loglog(m, q, color=C[t], lw=0.6, alpha=0.6, ls='-' if an == 'pattern_lowdc' else '--')
    if mode == 'all_dm':
        for f, lab, ls in (('DAMIC-M_2025_QEDark_DMe_ulightmediator.txt', 'DAMIC-M 2025, QEdark recast', '-'),
                           ('damic-m_1kgyear_mike.csv', 'DAMIC-M 1 kg yr proj., QEdark recast', ':')):
            m, q = pub(f); a.loglog(m, q, color='#d62728', ls=ls, lw=1.0, label=lab)
    a.set_title('(a) MCPs = all of the DM' if mode == 'all_dm' else '(b) irreducible frozen-in MCP background', fontsize=7.5, loc='left')
    a.set_xlabel('$m_\\chi$ (MeV)'); a.grid(color='#e4e4e0', lw=0.5); a.set_xlim(0.01, 1000); a.set_ylim(1e-14, 1e-8)
ax[0].set_ylabel('effective charge $Q$ (90% CL upper limit)'); ax[0].legend(fontsize=5.6, frameon=False, loc='upper right')
fig.tight_layout(); fig.savefig(os.path.join(ROOT, 'results', 'millicharge_limits.png'), dpi=170)
