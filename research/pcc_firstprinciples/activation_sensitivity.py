"""How much can electrically inactive phosphorus move the collection depth, now that the Si has no plateau?

Physics (corrected 2026-12-14): the ~3e20 cm^-3 SIMS plateau is the inner in-situ-doped polysilicon, i.e. the phosphorus source
and the contact. The crystalline Si holds only the diffusion tail, which starts at ~3e20 at the poly/Si interface and falls by
one e-fold per lam1 (SIMS 0.43-0.52 um). So P above ~1e20 exists only in the first ~lam1 ln(3) ~ 0.5 um of Si, and an
activation ceiling n_max (P above it sitting in neutral clusters such as P_nV) only changes that thin layer.

Model: H4 (Fermi-Dirac + Mott ionization, many-body band-gap narrowing, eeh Auger on the free-electron density) with the doping
and surface of its Fe-55 calibration (data/pcc/cce_h4_manybody.json). The electrically active profile N_act(z) = min(N(z), n_max)
replaces N everywhere (free electrons, Auger, built-in field, band-gap narrowing, mobility): inactive clusters are neutral.
For scale the same table gives the effect of scaling the Auger coefficient.

Output: research/pcc_firstprinciples/results/activation_sensitivity.json, and a printed table.
Run: python research/pcc_firstprinciples/activation_sensitivity.py
"""
import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'src'))
from dmtargets.cce_models import N_BULK, cce, crossings, doping   # noqa: E402

TGT = np.array([1.7, 3.1, 4.0])
CAPS = (None, 2e20, 1e20, 5e19, 3e19)
C_SCALE = (1.0, 0.3, 0.1, 0.03)
C0 = 2.8e-31


def main():
    cal = json.load(open(REPO / 'data' / 'pcc' / 'cce_h4_manybody.json'))['calibration']
    dop = dict(lam1=cal['lam1'], lam2=cal['lam2'])
    S = cal['S_cm_s']
    assert cal.get('z_p', 0.0) < 1e-3, 'expects the no-plateau calibration'
    z = np.linspace(0, 8, 1601)
    N = doping(z, **dop) - N_BULK
    rows = []
    for cap in CAPS:
        Nact = N if cap is None else np.minimum(N, cap)
        phi = cce('H4', z, S_cm_s=S, T=135.0, C_auger=C0, table=(z, Nact))
        c = np.array(crossings(z, phi))
        z_cap = 0.0 if cap is None else float(np.interp(-np.log(cap), -np.log(N), z))   # depth where N falls to the cap
        rows.append(dict(kind='activation_cap', n_max=cap, depth_above_cap_um=z_cap, crossings_um=c.tolist(),
                         rms_um=float(np.sqrt(np.mean((c - TGT) ** 2))), eta_0p5um=float(np.interp(0.5, z, phi))))
    for f in C_SCALE:
        phi = cce('H4', z, S_cm_s=S, T=135.0, C_auger=C0 * f, **dop)
        c = np.array(crossings(z, phi))
        rows.append(dict(kind='auger_scale', C_auger=C0 * f, crossings_um=c.tolist(),
                         rms_um=float(np.sqrt(np.mean((c - TGT) ** 2))), eta_0p5um=float(np.interp(0.5, z, phi))))
    out = dict(model='H4, 135 K', calibration=cal, targets_um=TGT.tolist(), rows=rows,
               note='N_act = min(N, n_max) everywhere (inactive P neutral); no plateau in the Si (SIMS plateau = poly).')
    res = Path(__file__).resolve().parent / 'results'
    res.mkdir(exist_ok=True)
    json.dump(out, open(res / 'activation_sensitivity.json', 'w'), indent=1)
    print(f"H4 calibration: lam1 {cal['lam1']:.3f}, lam2 {cal['lam2']:.3f} um, S {S:.0e} cm/s")
    for r in rows:
        lab = (f"n_max {r['n_max']:.0e} (Si depth above it {r['depth_above_cap_um']:.2f} um)" if r['kind'] == 'activation_cap' and
               r['n_max'] else 'all P active' if r['kind'] == 'activation_cap' else f"C_auger {r['C_auger']:.2e}")
        print(f"{lab:48s} 10/50/90 % at " + '/'.join(f'{v:.2f}' for v in r['crossings_um']) +
              f" um, rms {r['rms_um']:.3f}, eta(0.5 um) {r['eta_0p5um']:.1e}")


if __name__ == '__main__':
    main()
