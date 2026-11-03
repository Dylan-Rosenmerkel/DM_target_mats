"""Millicharge limits re-expressed as DM-electron cross sections (ultralight-mediator convention, q_ref = alpha m_e):
  sigma_e(Q, m) = 16 pi alpha^2 Q^2 mu_chi e^2 / (alpha m_e)^4.
  * all-DM: sigma_e,UL = sigma_e(Q_UL) -- directly comparable with published light-mediator limits and the freeze-in line;
  * frozen-in background: the rate constrains f * sigma_e with f = (Q/Q_relic)^2, so we plot the effective f(Q_UL) sigma_e(Q_UL)
    (the cross section a 100%-DM population would need to give the same rate). -> results/millicharge_limits_sigma.png"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..')
sys.path.insert(0, ROOT)
from mcp.rates import sigma_e_equivalent
from mcp.abundance import Q_relic
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = json.load(open(os.path.join(ROOT, 'results', 'limits.json')))
LM = os.path.expanduser('~/work/ccd_build/src/data/previous_limits/light_mediator')


def pub(f):
    rows = []
    for l in open(os.path.join(LM, f)):
        l = l.replace(',', ' ').split()
        try:
            rows.append((float(l[0]), float(l[1])))
        except (ValueError, IndexError):
            pass
    a = np.array(sorted(rows)); return a[:, 0], a[:, 1]


fig, a = plt.subplots(figsize=(4.6, 3.6))
m, s = pub('direct_detection_envelope.csv'); a.fill_between(m, s, 1e-25, color='#cccccc', alpha=0.6, lw=0, label='existing direct detection (envelope)')
mm = np.geomspace(0.3, 300, 40)
a.loglog(mm, [sigma_e_equivalent(Q_relic(x * 1e6), x * 1e6) for x in mm], color='#222222', lw=1.2, label='freeze-in (this module)')
m, s = pub('DAMIC-M_2025_QEDark_DMe_ulightmediator.txt'); a.loglog(m, s, color='#d62728', lw=1.0, label='DAMIC-M 2025 (QEdark)')
out = {}
for k, v in R.items():
    t, an, md, var = (k.split('|') + ['cascade_mc'])[:4]
    m, q = np.array(v['mchi_MeV']), np.array(v['Q_UL'])
    ok = q < 0.9e-6
    if md == 'freeze_in':
        qr = np.array([Q_relic(x * 1e6) for x in m]); ok &= (q < qr) & (m <= 300)
        sig = np.array([sigma_e_equivalent(x, y * 1e6) for x, y in zip(q, m)]) * np.minimum((q / qr) ** 2, 1)
    else:
        sig = np.array([sigma_e_equivalent(x, y * 1e6) for x, y in zip(q, m)])
    out[k] = dict(mchi_MeV=m[ok].tolist(), sigma_e_cm2=sig[ok].tolist())
    a.loglog(m[ok], sig[ok], color='#6b6b6b' if md == 'all_dm' else '#1baf7a', ls='-' if an == 'pattern_lowdc' else '--',
             lw=1.6 if an == 'pattern_lowdc' else 1.0,
             label=f"Si 1 kg yr {'pattern' if an == 'pattern_lowdc' else '$n_e$=1-20'}, {'all DM' if md == 'all_dm' else 'frozen-in bkg ($f\\,\\bar\\sigma_e$)'}")
json.dump(out, open(os.path.join(ROOT, 'results', 'limits_sigma.json'), 'w'), indent=1)
a.set_xlim(0.3, 1000); a.set_ylim(1e-44, 1e-28); a.set_xlabel('$m_\\chi$ (MeV)'); a.set_ylabel('$\\bar\\sigma_e$ (cm$^2$), $F_{DM}=(\\alpha m_e/q)^2$')
a.grid(color='#e4e4e0', lw=0.5); a.legend(fontsize=5.4, frameon=False, loc='upper right')
fig.tight_layout(); fig.savefig(os.path.join(ROOT, 'results', 'millicharge_limits_sigma.png'), dpi=170)
for k, v in out.items():
    i = int(np.argmin(v['sigma_e_cm2'])); print(k, 'min %.2e cm2 at %.3g MeV' % (v['sigma_e_cm2'][i], v['mchi_MeV'][i]))
