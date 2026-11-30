"""Back-of-envelope: can DAMIC-M set competitive limits on millicharged particles (MCPs)? (2026-11-03)

(A) MCPs = all of the DM (halo, Maxwellian). A massless-photon (or ultralight dark photon) exchange is exactly the 'ultralight
    mediator' DM-electron benchmark, sigma_e = 16 pi alpha^2 Q^2 mu_ce^2 / (alpha m_e)^4 (Essig+ 2012; Iles, Heeba & Schutz 2025,
    Eq. 8). Any published light-mediator sigma_e limit is therefore a limit on Q, assuming MCPs are all of the DM.
(B) Irreducible frozen-in MCP background (Iles, Heeba & Schutz, PRL 134, 121002 (2025)): for any Q the MCPs freeze in with
    Omega_MCP/Omega_DM = (Q/Q_relic(m))^2 (freeze-in yield ~ Q^2), so the rate scales as f*sigma_e ~ Q^4/Q_relic^2. A 100%-DM
    exclusion Q_100(m) then becomes Q_lim = sqrt(Q_100 * Q_relic), valid for Q_lim < Q_relic.
(C) Relativistic atmospheric MCPs (Plestid+ 2020): flux ~ eps^2 * F0 at m < m_eta/2; per-track mean ionization
    N_e = eps^2 * (dN/dx)_MIP * t; DAMIC-M: 670 um CCDs, ~80 e-h/um for a MIP. Signal: >=2 aligned single-electron hits.
Inputs: CCDarkSens data/previous_limits/light_mediator (DAMIC-M 2025, DAMIC-M 1 kg yr projection, SENSEI, XENON, PandaX, freeze-in).
Output: latex/figures/millicharge_bote.png, data/benchmarks/millicharge_bote.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
LM = dmt_expand('~/work/ccd_build/src/data/previous_limits/light_mediator')
ALPHA, ME, HBARC = 1 / 137.036, 0.51099895e6, 1.97327e-5          # -, eV, eV cm


def load(f):
    rows = []
    for l in open(os.path.join(LM, f)):
        l = l.replace(',', ' ').split()
        try:
            rows.append((float(l[0]), float(l[1])))
        except (ValueError, IndexError):
            pass
    a = np.array(sorted(rows)); return a[:, 0], a[:, 1]


def Q_of_sigma(m_MeV, sigma_cm2):
    """Effective charge for a light-mediator sigma_e (MCPs = all of the DM)."""
    mu = m_MeV * 1e6 * ME / (m_MeV * 1e6 + ME)
    s = sigma_cm2 / HBARC ** 2                                    # eV^-2
    return np.sqrt(s * (ALPHA * ME) ** 4 / (16 * np.pi * ALPHA ** 2 * mu ** 2))


mf, sf = load('Freeze_in_limit.csv')                              # freeze-in relic line (sigma_e for Omega_MCP = Omega_DM)
Qrel = lambda m: np.exp(np.interp(np.log(m), np.log(mf), np.log(Q_of_sigma(mf, sf))))
EXPTS = {'DAMIC-M 2025 (1.3 kg d)': 'DAMIC-M_2025_QEDark_DMe_ulightmediator.txt', 'DAMIC-M 1 kg yr (projection)': 'damic-m_1kgyear_mike.csv',
         'SENSEI@SNOLAB': 'SENSEI.csv', 'XENON': 'Xenon.csv', 'PandaX-4T': 'Panda4T.csv', 'direct-detection envelope': 'direct_detection_envelope.csv'}
out = {'freeze_in_Q_relic': {f'{m:g}MeV': float(Qrel(m)) for m in (0.01, 0.1, 1, 10, 100)}}
for name, f in EXPTS.items():
    m, s = load(f); Q100 = Q_of_sigma(m, s); Qr = Qrel(np.clip(m, mf[0], mf[-1]))
    Qbg = np.where(Q100 < Qr, np.sqrt(Q100 * Qr), np.nan)
    out[name] = dict(m_MeV=m.tolist(), Q_allDM=Q100.tolist(), Q_background=Qbg.tolist())
    i = int(np.nanargmin(Q100))
    print(f'{name:30s} best Q(all DM) {Q100[i]:.1e} at {m[i]:.3g} MeV; reaches freeze-in line where Q100<Q_relic: '
          f'{"%.2g-%.2g MeV" % (m[Q100 < Qr].min(), m[Q100 < Qr].max()) if (Q100 < Qr).any() else "nowhere"}; '
          f'best MCP-background Q {np.nanmin(Qbg) if np.isfinite(Qbg).any() else float("nan"):.1e}')
# (C) relativistic atmospheric MCPs through DAMIC-M (order of magnitude)
F0 = 1e-2              # MCP flux / eps^2 at sea level for m < ~100 MeV [cm^-2 s^-1] (meson Dalitz decays; Plestid+ 2020 order)
AREA = 208 * 9.2 * 2.3 # cm^2: DAMIC-M 208 CCDs of 6144 x 1536 pix x 15 um
T, NMIP, YR = 670e-4, 80 * 1e4, 3.15e7   # cm, e-h per cm for a MIP, s
res = []
for eps in (1e-2, 3e-3, 1e-3, 3e-4):
    lam = eps ** 2 * NMIP * T                                     # mean e-h per track
    p2 = 1 - np.exp(-lam) * (1 + lam)                             # >= 2 aligned hits on one track
    n = F0 * eps ** 2 * AREA * YR * p2
    res.append(dict(eps=eps, mean_e_per_track=lam, tracks_per_year=F0 * eps ** 2 * AREA * YR, events_ge2_per_year=n))
    print(f'eps {eps:.0e}: <N_e>/track {lam:.3g}, tracks/yr {F0 * eps**2 * AREA * YR:.3g}, >=2-hit tracks/yr {n:.3g}')
out['atmospheric_tracks'] = res
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'millicharge_bote.json'), 'w'), indent=1)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True)
mm = np.geomspace(mf[0], mf[-1], 200)
for a in ax:
    a.loglog(mm, Qrel(mm), color='#222222', lw=1.2, label='freeze-in: $\\Omega_{\\rm MCP}=\\Omega_{\\rm DM}$')
C = {'DAMIC-M 2025 (1.3 kg d)': '#d62728', 'DAMIC-M 1 kg yr (projection)': '#d62728', 'SENSEI@SNOLAB': '#2a78d6', 'XENON': '#6b6b6b', 'PandaX-4T': '#1baf7a'}
for name, c in C.items():
    d = out[name]; ls = '--' if 'projection' in name else '-'
    ax[0].loglog(d['m_MeV'], d['Q_allDM'], color=c, ls=ls, lw=1.4, label=name)
    ax[1].loglog(d['m_MeV'], d['Q_background'], color=c, ls=ls, lw=1.4)
ax[0].set_title('(A) MCPs = all of the DM', fontsize=7.5, loc='left'); ax[1].set_title('(B) irreducible frozen-in MCP background', fontsize=7.5, loc='left')
for a in ax:
    a.set_xlabel('$m_\\chi$ (MeV)'); a.grid(color='#e4e4e0', lw=0.5); a.set_xlim(0.3, 1e3)
ax[0].set_ylabel('effective charge $Q$ excluded above'); ax[0].legend(fontsize=6, frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'millicharge_bote.png'), dpi=170)
