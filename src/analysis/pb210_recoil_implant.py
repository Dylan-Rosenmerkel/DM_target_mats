"""Where does surface 210Pb sit? Recoil implantation of radon daughters into the backside stack, from stopping theory (2026-11-26).

Radon (222Rn) in air decays; its daughter 218Po (charged, sticky) plates out on the OUTER surface. Then:
  218Po --alpha 6.00 MeV--> 214Pb  recoil 112 keV (isotropic: half into the surface, half ejected back out)
  214Pb --beta--> 214Bi --beta--> 214Po (beta recoils ~eV: no motion)
  214Po --alpha 7.69 MeV--> 210Pb  recoil 146 keV, isotropic from wherever 214Pb stopped (outward recoils from shallow depths escape)
So the 210Pb depth profile follows from two heavy-ion ranges, with no free parameter.
Ion ranges: ZBL universal nuclear stopping + Lindhard-Scharff electronic stopping, Bragg additivity for compounds; total path
R = int dE / S(E), projected range Rp = R / (1 + M2 / (3 M1)) (heavy ion, light target), range straggling dRp/Rp =
(2/3) sqrt(M1 M2) / (M1 + M2) (LSS). Depth of a recoil launched at polar angle theta from depth z: z + Rp cos(theta) + N(0, dRp).
Validation vs the standard implantation tables (Gibbons; 100 keV in Si): the straight-path estimate is ~1.4x too long for heavy ions
(As 80 vs 58 nm, Sb 62 vs 43 nm: path tortuosity and the crude Rp/R), and worse for light ions (B 586 vs 307 nm, electronic-dominated,
irrelevant here). We therefore scale Rp by C_TAB = 0.71, the mean of the As and Sb ratios; 100 keV Au then gives 38 nm (SRIM ~33 nm).
Output: data/pcc/pb210_recoil_implant.json.
"""
import json, os
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
rng = np.random.default_rng(214)
C_TAB = 0.5 * (58.0 / 80.2 + 43.0 / 61.6)            # calibration on tabulated As/Sb 100 keV ranges in Si (see docstring)
NA = 6.02214076e23
# target: list of (Z, M, atom fraction), atomic density (atoms/cm^3)
TARGETS = {'Si': ([(14, 28.086, 1.0)], 2.329 / 28.086 * NA),
           'SiO2': ([(14, 28.086, 1 / 3), (8, 15.999, 2 / 3)], 2.20 / 60.08 * NA * 3),
           'Si3N4': ([(14, 28.086, 3 / 7), (7, 14.007, 4 / 7)], 3.17 / 140.28 * NA * 7)}


def s_nuc(Z1, M1, Z2, M2, E_keV):
    """ZBL universal nuclear stopping, eV / (1e15 atoms/cm^2)."""
    a = Z1 ** 0.23 + Z2 ** 0.23
    eps = 32.53 * M2 * E_keV / (Z1 * Z2 * (M1 + M2) * a)
    sn = np.where(eps <= 30, 0.5 * np.log(1 + 1.1383 * eps) / (eps + 0.01321 * eps ** 0.21226 + 0.19593 * eps ** 0.5),
                  np.log(eps) / (2 * eps))
    return 8.462 * Z1 * Z2 * M1 * sn / ((M1 + M2) * a)


def s_el(Z1, M1, Z2, E_keV):
    """Lindhard-Scharff electronic stopping, eV / (1e15 atoms/cm^2); E in keV."""
    return 1.212 * Z1 ** (7 / 6) * Z2 / ((Z1 ** (2 / 3) + Z2 ** (2 / 3)) ** 1.5 * np.sqrt(M1)) * np.sqrt(E_keV)


def ranges(Z1, M1, E0_keV, target):
    comp, n = TARGETS[target]
    E = np.linspace(1e-3, E0_keV, 4000)
    S = sum(f * (s_nuc(Z1, M1, Z2, M2, E) + s_el(Z1, M1, Z2, E)) for Z2, M2, f in comp)       # eV/(1e15 at/cm^2)
    S_eV_per_nm = S * n / 1e15 * 1e-7
    Rtot = np.trapezoid(1000.0 / S_eV_per_nm, E)                                                  # nm
    M2m = sum(f * M2 for _, M2, f in comp)
    Rp = C_TAB * Rtot / (1 + M2m / (3 * M1))
    dRp = Rp * (2 / 3) * np.sqrt(M1 * M2m) / (M1 + M2m)
    return float(Rp), float(dRp), float(S_eV_per_nm[-1])


au = ranges(79, 196.97, 100.0, 'Si')
print(f'validation: 100 keV Au in Si: Rp = {au[0]:.1f} nm (SRIM ~33 nm), dRp {au[1]:.1f} nm', flush=True)
out = dict(validation_Au100keV_Si_Rp_nm=au[0], targets={})
N = 400000
for tg in ('Si3N4', 'SiO2', 'Si'):
    rp1, d1, _ = ranges(82, 214.0, 112.0, tg)          # 214Pb recoil from 218Po alpha
    rp2, d2, _ = ranges(82, 210.0, 146.5, tg)          # 210Pb recoil from 214Po alpha
    c1 = rng.uniform(-1, 1, N); z1 = rp1 * c1 + rng.normal(0, d1, N)
    keep1 = z1 > 0                                      # 214Pb implanted (else ejected into the air)
    c2 = rng.uniform(-1, 1, N); z2 = z1 + rp2 * c2 + rng.normal(0, d2, N)
    keep2 = keep1 & (z2 > 0)
    zz = z2[keep2]
    res = dict(Rp_214Pb_nm=rp1, dRp_214Pb_nm=d1, Rp_210Pb_nm=rp2, dRp_210Pb_nm=d2, frac_214Pb_implanted=float(keep1.mean()),
               frac_210Pb_retained=float(keep2.mean()), depth_percentiles_nm={p: float(np.percentile(zz, p)) for p in (10, 50, 90, 99)},
               mean_depth_nm=float(zz.mean()))
    out['targets'][tg] = res
    print(f'{tg:6s}: Rp(214Pb, 112 keV) {rp1:.0f} nm, Rp(210Pb, 146 keV) {rp2:.0f} nm; 210Pb retained {keep2.mean():.2f} of decays; '
          f'depth 50/90/99% {np.percentile(zz,50):.0f}/{np.percentile(zz,90):.0f}/{np.percentile(zz,99):.0f} nm', flush=True)
json.dump(out, open(os.path.join(R, 'data', 'pcc', 'pb210_recoil_implant.json'), 'w'), indent=1)
