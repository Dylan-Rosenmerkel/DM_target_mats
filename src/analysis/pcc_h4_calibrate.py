"""H4 back-contact collection model (Fermi-Dirac + Mott ionization + many-body band-gap narrowing, dmtargets.cce_models),
calibrated so that at 135 K (S = 1e5 cm/s) it reproduces the Fe-55 collection points 10/50/90 % at 1.7/3.1/4.0 um; the same doping
is then evaluated at 185 K. Writes data/pcc/cce_h4_manybody.json (calibration, z grid, CCE per temperature, 210Pb point-deposit feed
per bin), the file read by pcc_track_mc.py / pcc_bi210_mc.py / pcc_track_scans.py / fe55_smearing.py (PROFILE_SET h4).
2026-12-14: committed generator (the original was not; audit A3), rerun after the Auger fix (the eeh Auger term now uses the
Fermi-Dirac + Mott free-electron density, not the Boltzmann one that saturates near Nc). Later on 2026-12-14: the SIMS plateau is
the poly (user), so the Si profile has no plateau; the fit has two shape parameters (lam1, lam2) and z_p is fixed at 0 (it had
fitted to 8e-10 um anyway).
"""
import json, os, sys
import numpy as np
from scipy.optimize import minimize
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
from dmtargets.cce_models import cce, crossings   # noqa: E402
from dmtargets.pcc_background import pcc_ne_spectrum_profile   # noqa: E402

z = np.linspace(0, 8, 1601); TGT = np.array([1.7, 3.1, 4.0]); S = 1e5


def loss(x):
    lam2, lam1 = x
    if lam2 < 0.05 or lam1 < 0.05:
        return 1e3
    c = np.array(crossings(z, cce('H4', z, S_cm_s=S, T=135.0, lam2=lam2, lam1=lam1)))
    return float(np.sum((c - TGT) ** 2)) if np.all(np.isfinite(c)) else 1e3


def main():
    best = None
    for x0 in ([0.30, 1.38], [0.45, 0.47], [0.7, 0.47], [0.3, 0.9], [0.49, 1.0]):
        r = minimize(loss, x0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-8, maxiter=2000))
        print('start', x0, '->', [round(v, 4) for v in r.x], 'rms', round(float(np.sqrt(r.fun / 3)), 4), flush=True)
        if best is None or r.fun < best.fun:
            best = r
    dop = dict(lam2=float(best.x[0]), lam1=float(best.x[1]))
    PB = 56e-9 * 86400 * 38.0 / (2.33 * 38.0 * 0.0675 / 1000.0) * 365.25        # as pcc_cce_models.py
    src = [dict(kind='surface', rate_per_kg_year=PB, lambda_um=3.0, E_lo_eV=1000.0, E_hi_eV=60000.0)]
    out = dict(calibration=dict(dop, z_p=0.0, rms_um=float(np.sqrt(best.fun / 3)), S_cm_s=S, auger='FD+Mott free-electron density (2026-12-14)'),
               z_um=z.tolist(), cce={}, points_feed={}, crossings={}, onset={})
    for T in (135.0, 185.0):
        key = f'H4_{T:.0f}K'
        p = cce('H4', z, S_cm_s=S, T=T, **dop)
        pm = np.maximum.accumulate(p) + 1e-12 * np.arange(len(p))
        feed = np.asarray(pcc_ne_spectrum_profile(src, lambda e, _p=pm: np.interp(e, _p, z), kmax=30, nE=60)['total'])
        out['cce'][key] = p.tolist(); out['points_feed'][key] = feed.tolist(); out['crossings'][key] = crossings(z, p)
        out['onset'][key] = {f'{q:g}': float(np.interp(q, z, p)) for q in (0.0, 0.25, 0.5, 1.0, 1.5)}
        print(f'{key}: 10/50/90 % at ' + '/'.join(f'{c:.2f}' for c in out['crossings'][key]) + ' um; eta(0, 0.5, 1 um) = ' +
              ', '.join(f"{out['onset'][key][k]:.1e}" for k in ('0', '0.5', '1')) + f'; 210Pb points k 1-5: {np.sum(feed[1:6]):.3g}',
              flush=True)
    print('calibration', out['calibration'])
    json.dump(out, open(os.path.join(R, 'data', 'pcc', 'cce_h4_manybody.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
