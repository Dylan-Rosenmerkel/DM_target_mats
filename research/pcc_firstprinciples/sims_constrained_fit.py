"""Fe-55 calibration of the back contact with the measured part of the Si profile held at the SIMS values.

With the corrected physics (2026-12-14: the ~3e20 SIMS plateau is the poly; the Si holds only the diffusion tail), the Si profile
from 3e20 at the interface down to 3e19 is MEASURED (e-folding lam1 = 0.43-0.52 um). Only the tail below 3e19 (lam2), which the
SIMS did not reach, is unmeasured. The production calibrations (src/analysis/pcc_h4_calibrate.py, pcc_cce_models.py) still fit
lam1 freely; H4 returns lam1 = 1.0 um, twice the SIMS value. Here lam1 is fixed at 0.43 / 0.47 / 0.52 um and only lam2 is fitted,
for a range of eeh Auger coefficients C, to see which effective C the Fe-55 points (10/50/90 % at 1.7/3.1/4.0 um) want when the
profile is the measured one. That C is what the first-principles Auger calculation must deliver.
Part 2: the same with a free depth offset d between the model's origin (the poly/Si interface) and the origin of the Fe-55 depths
(targets 1.7/3.1/4.0 - d). d ~ 0.9 um would mean the Fe-55 depths are counted from the outer surface of the ~0.9 um coating stack.

Model: H4 (Fermi-Dirac + Mott ionization, many-body band-gap narrowing), 135 K, S = 1e5 cm/s (direct poly contact), all P active.
Output: research/pcc_firstprinciples/results/sims_constrained_fit.json and a printed table.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize, minimize_scalar

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'src'))
from dmtargets.cce_models import cce, crossings   # noqa: E402

TGT = np.array([1.7, 3.1, 4.0])
Z = np.linspace(0, 8, 1601)
S = 1e5
LAM1 = (0.43, 0.47, 0.52)
CS = (2.8e-31, 1.0e-31, 3.0e-32, 1.0e-32, 3.0e-33)


def fit(lam1, C):
    def loss(lam2):
        c = np.array(crossings(Z, cce('H4', Z, S_cm_s=S, T=135.0, C_auger=C, lam1=lam1, lam2=lam2)))
        return float(np.sum((c - TGT) ** 2)) if np.all(np.isfinite(c)) else 1e3
    r = minimize_scalar(loss, bounds=(0.2, 2.5), method='bounded', options=dict(xatol=1e-4))
    phi = cce('H4', Z, S_cm_s=S, T=135.0, C_auger=C, lam1=lam1, lam2=r.x)
    c = np.array(crossings(Z, phi))
    return dict(lam1=lam1, C_auger=C, lam2=float(r.x), crossings_um=c.tolist(), rms_um=float(np.sqrt(np.mean((c - TGT) ** 2))),
                eta_0p5um=float(np.interp(0.5, Z, phi)), eta_1um=float(np.interp(1.0, Z, phi)))


def fit_offset(lam1, C):
    def loss(x):
        lam2, d = x
        if lam2 < 0.2 or not (-0.5 < d < 2.0):
            return 1e3
        c = np.array(crossings(Z, cce('H4', Z, S_cm_s=S, T=135.0, C_auger=C, lam1=lam1, lam2=lam2)))
        return float(np.sum((c - (TGT - d)) ** 2)) if np.all(np.isfinite(c)) else 1e3
    r = min((minimize(loss, x0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-9)) for x0 in ([0.7, 0.3], [0.5, 0.7],
                                                                                                    [0.9, 0.0])), key=lambda q: q.fun)
    lam2, d = (float(v) for v in r.x)
    c = np.array(crossings(Z, cce('H4', Z, S_cm_s=S, T=135.0, C_auger=C, lam1=lam1, lam2=lam2)))
    return dict(lam1=lam1, C_auger=C, lam2=lam2, offset_um=d, crossings_plus_offset_um=(c + d).tolist(),
                rms_um=float(np.sqrt(r.fun / 3)))


def main():
    rows = []
    for lam1 in LAM1:
        for C in CS:
            r = fit(lam1, C)
            rows.append(r)
            print(f"lam1 {lam1:.2f}  C {C:.1e}:  lam2 {r['lam2']:.3f} um, 10/50/90 % at " +
                  '/'.join(f'{v:.2f}' for v in r['crossings_um']) + f" um, rms {r['rms_um']:.3f}, eta(0.5 um) {r['eta_0p5um']:.1e}",
                  flush=True)
    rows_off = []
    for lam1 in LAM1:
        for C in (1.0e-30,) + CS[:3]:
            r = fit_offset(lam1, C)
            rows_off.append(r)
            print(f"offset fit: lam1 {lam1:.2f}  C {C:.1e}:  lam2 {r['lam2']:.3f} um, offset {r['offset_um']:.3f} um, crossings + offset " +
                  '/'.join(f'{v:.2f}' for v in r['crossings_plus_offset_um']) + f" um, rms {r['rms_um']:.3f}", flush=True)
    res = Path(__file__).resolve().parent / 'results'
    res.mkdir(exist_ok=True)
    json.dump(dict(model='H4, 135 K, S 1e5 cm/s, no plateau in the Si, lam1 fixed at the SIMS value, lam2 fitted', targets_um=TGT.tolist(),
                   rows=rows, rows_free_offset=rows_off), open(res / 'sims_constrained_fit.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
