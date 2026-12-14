"""Back-contact calibration with the geometry the user gave on 2026-12-14:
- the Fe-55 collection depths (10/50/90 % at 1.7/3.1/4.0 um) are counted from the OUTER surface of the CCD;
- the poly is ~1 um and is the ohmic contact through which the front-side-applied substrate voltage reaches the back;
- the ~3e20 SIMS plateau is that poly; the crystalline Si holds only the P diffusion tail.
The back-side ToF-SIMS (docs/ccd_discovery_summary-2/figures/tofsims_back.png) puts the poly/Si interface at ~1.4-1.6 um below the
outer surface (P starts to fall at ~1.45 um, where the interfacial SiO2Cs2+ bump sits; the depth axis is Si-calibrated, so the
oxide/nitride layers above carry ~30 % depth uncertainty). Everything above the Si (oxides, nitride, both polys) is dead:
holes made there never reach the bulk. So the targets in the model coordinate (z' below the poly/Si interface) are
1.7/3.1/4.0 - d with d = 1.4 / 1.5 / 1.6 um.

Free parameters: the tail e-folding below 3e19 (lam2, beyond the SIMS) and an effective eeh Auger coefficient C (the quantity the
first-principles calculation, queue 77, will provide). Fixed: lam1 at the SIMS value 0.43 / 0.47 / 0.52 um; the interface
boundary is the ohmic poly contact, bracketed by the poly-emitter S = 1e5 cm/s and S -> infinity (1e9 cm/s).
Model: H4 (Fermi-Dirac + Mott ionization, many-body band-gap narrowing), 135 K, all P active.
Output: research/pcc_firstprinciples/results/fe55_outer_origin_fit.json and a printed table.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'src'))
from dmtargets.cce_models import cce, crossings   # noqa: E402

TGT_OUTER = np.array([1.7, 3.1, 4.0])
Z = np.linspace(0, 8, 1601)
DS = (1.4, 1.5, 1.6)
LAM1 = (0.43, 0.47, 0.52)
SS = (1e5, 1e9)


def fit(d, lam1, S):
    tgt = TGT_OUTER - d

    def loss(x):
        lam2, lc = x
        if not (0.15 < lam2 < 3.0 and -34.0 < lc < -29.0):
            return 1e3
        c = np.array(crossings(Z, cce('H4', Z, S_cm_s=S, T=135.0, C_auger=10 ** lc, lam1=lam1, lam2=lam2)))
        return float(np.sum((c - tgt) ** 2)) if np.all(np.isfinite(c)) else 1e3
    starts = ([0.5, -31.5], [0.8, -32.0], [0.6, -31.0], [1.0, -32.5])
    r = min((minimize(loss, x0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-10, maxiter=600)) for x0 in starts),
            key=lambda q: q.fun)
    lam2, lc = (float(v) for v in r.x)
    phi = cce('H4', Z, S_cm_s=S, T=135.0, C_auger=10 ** lc, lam1=lam1, lam2=lam2)
    c = np.array(crossings(Z, phi))
    return dict(d_um=d, lam1=lam1, S_cm_s=S, lam2=lam2, C_eff=10 ** lc, crossings_si_um=c.tolist(),
                crossings_outer_um=(c + d).tolist(), rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))),
                eta_si_0p1um=float(np.interp(0.1, Z, phi)))


def main():
    rows = []
    for d in DS:
        for lam1 in LAM1:
            for S in SS:
                r = fit(d, lam1, S)
                rows.append(r)
                print(f"d {d:.1f}  lam1 {lam1:.2f}  S {S:.0e}:  C_eff {r['C_eff']:.2e}, lam2 {r['lam2']:.3f} um, 10/50/90 % at " +
                      '/'.join(f'{v:.2f}' for v in r['crossings_outer_um']) + f" um from the outer surface, rms {r['rms_um']:.3f}",
                      flush=True)
    res = Path(__file__).resolve().parent / 'results'
    res.mkdir(exist_ok=True)
    json.dump(dict(model='H4, 135 K, Fe-55 depths from the outer surface, Si from depth d, lam1 = SIMS, free lam2 and C_eff',
                   targets_outer_um=TGT_OUTER.tolist(), rows=rows), open(res / 'fe55_outer_origin_fit.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
