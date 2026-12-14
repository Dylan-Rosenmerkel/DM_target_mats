"""H4 back-contact collection model (Fermi-Dirac + Mott ionization + many-body band-gap narrowing, dmtargets.cce_models),
calibrated at 135 K to the user's Fe-55 collection points (10/50/90 % at 1.7/3.1/4.0 um FROM THE OUTER SURFACE); the same doping
and coefficients are then evaluated at 185 K. Writes data/pcc/cce_h4_manybody.json (calibration, z grid below the poly/Si
interface, CCE per temperature, 210Pb point-deposit feed per bin), the file read by pcc_track_mc.py / pcc_bi210_mc.py /
pcc_track_scans.py / fe55_smearing.py (PROFILE_SET h4).

Calibration (2026-12-14, after the user's corrections: the ~3e20 SIMS plateau is the poly, an ohmic contact; the Fe-55 depths
start at the outer surface):
- doping in the Si = the measured back-side SIMS (cce_models.sims_doping_table) from the poly/Si interface at D_STACK_UM = 1.45 um
  down to the end of the SIMS (~3e19), then an exponential tail with e-folding lam2 (free: the SIMS does not reach it);
- targets in the model coordinate: FE55_OUTER_UM - D_STACK_UM;
- free: lam2 and an EFFECTIVE eeh Auger coefficient C_eff (to be replaced by the first-principles C(n, T),
  research/pcc_firstprinciples, queue 77);
- the poly is an ohmic contact: S = s_ohmic(T), the thermionic hole velocity (2.2e6 cm/s at 135 K, 2.6e6 at 185 K). The Fe-55
  depths do not depend on S; the few-electron feed does, so the feed is also written for S = 1e4, 1e5 and infinity;
- 210Pb surface source exp(-z'/3 um) from the poly/Si interface, the convention of every PCC script (pcc_track_mc 'si' source).
  Counted from the outer surface instead it is exp(-(z' + D_STACK_UM)/3 um): the same shape, x exp(-1.45/3) = 0.62 on every
  k >= 1 bin (the stack is dead: its deposits feed k = 0 only).
Result: C_eff ~ 9e-32 cm^6/s, lam2 ~ 0.49 um, rms ~ 0.20 um; the interface depth (1.35-1.55 um) does not matter.
History: 2026-12-14 committed generator (audit A3), rerun after the Auger fix (FD + Mott free-electron density); earlier the same
day the fit used the analytic two-slope profile with both slopes free and the targets applied from the poly/Si interface
(lam1 1.0 um against the measured 0.43-0.52, rms 0.23).
"""
import json
import os
import sys

import numpy as np
from scipy.optimize import minimize

R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..')); sys.path.insert(0, os.path.join(R, 'src'))
from dmtargets.cce_models import D_STACK_UM, FE55_OUTER_UM, cce, crossings, s_ohmic, sims_doping_table   # noqa: E402
from dmtargets.pcc_background import pcc_ne_spectrum_profile   # noqa: E402

z = np.linspace(0, 8, 1601); S = s_ohmic(135.0)
TGT = np.array(FE55_OUTER_UM) - D_STACK_UM


def loss(x):
    lam2, lc = x
    if not (0.15 < lam2 < 3.0 and -34.0 < lc < -29.0):
        return 1e3
    c = np.array(crossings(z, cce('H4', z, S_cm_s=S, T=135.0, C_auger=10 ** lc, table=sims_doping_table(lam2, z_grid=z))))
    return float(np.sum((c - TGT) ** 2)) if np.all(np.isfinite(c)) else 1e3


def main():
    best = None
    for x0 in ([0.5, -31.5], [0.8, -32.0], [0.6, -31.0], [1.0, -32.5], [0.7, -30.6]):
        r = minimize(loss, x0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-10, maxiter=600))
        print('start', x0, '->', [round(float(v), 4) for v in r.x], 'rms', round(float(np.sqrt(r.fun / 3)), 4), flush=True)
        if best is None or r.fun < best.fun:
            best = r
    lam2, C = float(best.x[0]), float(10 ** best.x[1])
    tab = sims_doping_table(lam2, z_grid=z)
    PB = 56e-9 * 86400 * 38.0 / (2.33 * 38.0 * 0.0675 / 1000.0) * 365.25        # as pcc_cce_models.py
    src = [dict(kind='surface', rate_per_kg_year=PB, lambda_um=3.0, E_lo_eV=1000.0, E_hi_eV=60000.0)]

    def feed_of(p):
        pm = np.maximum.accumulate(p) + 1e-12 * np.arange(len(p))
        return np.asarray(pcc_ne_spectrum_profile(src, lambda e, _p=pm: np.interp(e, _p, z), kmax=30, nE=60)['total'])

    out = dict(calibration=dict(lam2=lam2, C_auger_eff=C, d_stack_um=D_STACK_UM, rms_um=float(np.sqrt(best.fun / 3)),
                                S_cm_s='s_ohmic(T)', S_135K=S, S_185K=s_ohmic(185.0),
                                targets_outer_um=list(FE55_OUTER_UM), profile='digitized back-side SIMS in the Si + exp tail lam2',
                                auger='FD+Mott free-electron density; C fitted (effective)',
                                pb210_source="surface, exp(-z'/3 um) from the poly/Si interface"),
               z_um=z.tolist(), profile_N=[float(v) for v in np.interp(z, tab[0], tab[1])],
               cce={}, points_feed={}, crossings={}, crossings_outer={}, onset={}, s_sensitivity={})
    for T in (135.0, 185.0):
        key = f'H4_{T:.0f}K'
        p = cce('H4', z, S_cm_s=s_ohmic(T), T=T, C_auger=C, table=tab)
        feed = feed_of(p)
        out['cce'][key] = p.tolist(); out['points_feed'][key] = feed.tolist(); out['crossings'][key] = crossings(z, p)
        out['crossings_outer'][key] = [c + D_STACK_UM for c in out['crossings'][key]]
        out['onset'][key] = {f'{q:g}': float(np.interp(q, z, p)) for q in (0.0, 0.25, 0.5, 1.0, 1.5)}
        print(f'{key}: 10/50/90 % at ' + '/'.join(f'{c:.2f}' for c in out['crossings_outer'][key]) + ' um from the outer surface; '
              'eta(Si depth 0, 0.5, 1 um) = ' + ', '.join(f"{out['onset'][key][k]:.1e}" for k in ('0', '0.5', '1')) +
              f'; 210Pb points k 1-5: {np.sum(feed[1:6]):.3g}', flush=True)
        sens = {}
        for Sx in (1e4, 1e5, 1e12):
            px = cce('H4', z, S_cm_s=Sx, T=T, C_auger=C, table=tab); fx = feed_of(px)
            sens[f'{Sx:g}'] = dict(crossings_outer=[c + D_STACK_UM for c in crossings(z, px)], eta0=float(px[0]),
                                   points_k1_5=float(np.sum(fx[1:6])))
        out['s_sensitivity'][key] = sens
        print('   S sensitivity:', {k: (round(v['eta0'], 6), round(v['points_k1_5'], 3)) for k, v in sens.items()}, flush=True)
    print('calibration', out['calibration'])
    json.dump(out, open(os.path.join(R, 'data', 'pcc', 'cce_h4_manybody.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
