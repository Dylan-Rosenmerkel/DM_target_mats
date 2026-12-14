"""Back-contact calibration on the MEASURED Si profile: the digitized back-side ToF-SIMS (sims_digitize.py) from the poly/Si
interface at depth d down to the end of the SIMS (2.42 um, ~3e19 cm^-3), then an exponential tail with e-folding lam2 (beyond
the SIMS, free). Fe-55 collection depths 10/50/90 % at 1.7/3.1/4.0 um from the OUTER surface (user, 2026-12-14), everything above
the Si dead, the poly an ohmic contact (S = 1e5 cm/s; S -> infinity gives the same crossings to 0.01 um, fe55_outer_origin_fit.py).
Free: lam2 and an effective eeh Auger coefficient C_eff. d = 1.35 / 1.45 / 1.55 um (SIMS: P starts to fall and the interfacial
SiO2Cs2+ bump sits at ~1.4-1.45 um; Si-calibrated depth axis).
Profile: dmtargets.cce_models.sims_doping_table (data/pcc/sims_back_P_digitized.json, src/analysis/sims_back_digitize.py).
Model: H4 (Fermi-Dirac + Mott ionization, many-body band-gap narrowing), 135 K, all P active (activation does not matter).
Output: research/pcc_firstprinciples/results/fe55_sims_table_fit.json
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / 'src'))
from dmtargets.cce_models import cce, crossings, sims_doping_table   # noqa: E402

TGT_OUTER = np.array([1.7, 3.1, 4.0])
Z = np.linspace(0, 8, 1601)
DS = (1.35, 1.45, 1.55)
S = 1e5


def fit(d):
    tgt = TGT_OUTER - d

    def loss(x):
        lam2, lc = x
        if not (0.15 < lam2 < 3.0 and -34.0 < lc < -29.0):
            return 1e3
        c = np.array(crossings(Z, cce('H4', Z, S_cm_s=S, T=135.0, C_auger=10 ** lc, table=sims_doping_table(lam2, d, Z))))
        return float(np.sum((c - tgt) ** 2)) if np.all(np.isfinite(c)) else 1e3
    starts = ([0.5, -31.5], [0.8, -32.0], [0.6, -31.0], [1.0, -32.5], [0.7, -30.6])
    r = min((minimize(loss, x0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-10, maxiter=600)) for x0 in starts),
            key=lambda q: q.fun)
    lam2, lc = (float(v) for v in r.x)
    tab = sims_doping_table(lam2, d, Z)
    phi = cce('H4', Z, S_cm_s=S, T=135.0, C_auger=10 ** lc, table=tab)
    c = np.array(crossings(Z, phi))
    # the standard coefficient on the same profile, for comparison
    phi0 = cce('H4', Z, S_cm_s=S, T=135.0, C_auger=2.8e-31, table=tab)
    c0 = np.array(crossings(Z, phi0))
    return dict(d_um=d, lam2=lam2, C_eff=10 ** lc, N_interface=float(tab[1][0]), crossings_outer_um=(c + d).tolist(),
                rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))), crossings_outer_C2p8e31_um=(c0 + d).tolist(),
                rms_C2p8e31_um=float(np.sqrt(np.mean((c0 - tgt) ** 2))), z_um=Z.tolist(), cce=phi.tolist())


def main():
    rows = []
    for d in DS:
        r = fit(d)
        rows.append(r)
        print(f"d {d:.2f} (N at interface {r['N_interface']:.2e}):  C_eff {r['C_eff']:.2e}, lam2 {r['lam2']:.3f} um, 10/50/90 % at " +
              '/'.join(f'{v:.2f}' for v in r['crossings_outer_um']) + f" um, rms {r['rms_um']:.3f};  with C 2.8e-31: " +
              '/'.join(f'{v:.2f}' for v in r['crossings_outer_C2p8e31_um']) + f" (rms {r['rms_C2p8e31_um']:.3f})", flush=True)
    json.dump(dict(model='H4, 135 K, digitized SIMS in the Si + exponential tail lam2, depths from the outer surface',
                   targets_outer_um=TGT_OUTER.tolist(), rows=rows),
              open(HERE / 'results' / 'fe55_sims_table_fit.json', 'w'))


if __name__ == '__main__':
    main()
