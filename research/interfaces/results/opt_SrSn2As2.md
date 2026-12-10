# Optimised stacks SrSn2As2 -> Si, T = 135.0 K, V = 5.0 V, absorber 5.0 um

## 1. How large may the first abrupt step out of the absorber be?

CCE of absorber | X, where X sits dE higher for the carrier (5 V drive):

| S at the interface (cm/s) | carrier | dE=0.00 | dE=0.02 | dE=0.04 | dE=0.06 | dE=0.08 | dE=0.10 | dE=0.15 | dE=0.20 | dE=0.30 |
|---|---|---|---|---|---|---|---|---|---|---|
| 4e+02 | e | 1.000 | 1.000 | 0.999 | 0.997 | 0.983 | 0.910 | 0.121 | 0.002 | 0.000 |
| 4e+02 | h | 1.000 | 1.000 | 0.999 | 0.997 | 0.983 | 0.910 | 0.121 | 0.002 | 0.000 |
| 1e+04 | e | 0.996 | 0.997 | 0.985 | 0.927 | 0.695 | 0.291 | 0.006 | 0.000 | 0.000 |
| 1e+04 | h | 0.996 | 0.997 | 0.985 | 0.927 | 0.695 | 0.291 | 0.006 | 0.000 | 0.000 |
| 7e+05 | e | 0.787 | 0.818 | 0.487 | 0.149 | 0.031 | 0.006 | 0.000 | 0.000 | 0.000 |
| 7e+05 | h | 0.787 | 0.818 | 0.487 | 0.149 | 0.031 | 0.006 | 0.000 | 0.000 | 0.000 |

## 2. Optimised stacks (losses on)

int0 = recombination at the absorber/first-layer interface, bulk0 = in the absorber. Grades are per interface (0 = abrupt).

| orientation | carrier | stack | first step (eV) | scenario | CCE | int0 | bulk0 | thick (nm) | grades (nm) | dipoles (eV) |
|---|---|---|---|---|---|---|---|---|---|---|
| (001) | e | SrSn2As2 / Si | - | abrupt | 0.000 | 0.669 | 0.331 | [] | [0.0] | - |
| (001) | e | SrSn2As2 / Si | - | engineered | 0.000 | 0.669 | 0.331 | [] | [0.0] | - |
| (001) | e | SrSn2As2 / Si | - | dipole | 0.000 | 0.669 | 0.331 | [] | [0.0] | {'0': 0.196} |
| (001) | e | SrSn2As2 / ZnO / GaN / Si | 0.207 | abrupt | 0.000 | 0.670 | 0.330 | [36.7, 25.1] | [0.0, 0.0, 0.0] | - |
| (001) | e | SrSn2As2 / ZnO / GaN / Si | 0.207 | engineered | 0.000 | 0.676 | 0.324 | [2.3, 2.5] | [0.0, 0.0, 0.0] | - |
| (001) | e | SrSn2As2 / ZnO / GaN / Si | 0.207 | dipole | 0.127 | 0.548 | 0.303 | [2.3, 3.5] | [0.0, 0.0, 0.0] | {'0': 0.184, '1': 0.174, '2': 0.049} |
| (001) | h | SrSn2As2 / Si | - | abrupt | 0.000 | 0.669 | 0.331 | [] | [0.0] | - |
| (001) | h | SrSn2As2 / Si | - | engineered | 0.000 | 0.669 | 0.331 | [] | [0.0] | - |
| (001) | h | SrSn2As2 / Si | - | dipole | 0.000 | 0.669 | 0.331 | [] | [0.0] | {'0': 0.196} |
| (001) | h | SrSn2As2 / WSe2 / Si | 0.503 | abrupt | 0.000 | 0.994 | 0.006 | [60.6] | [0.0, 0.0] | - |
| (001) | h | SrSn2As2 / WSe2 / Si | 0.503 | engineered | 0.000 | 0.994 | 0.006 | [5.0] | [0.0, 0.0] | - |
| (001) | h | SrSn2As2 / WSe2 / Si | 0.503 | dipole | 0.000 | 0.994 | 0.006 | [4.6] | [0.0, 0.0] | {'0': 0.196, '1': 0.063} |
| any | e | SrSn2As2 / Si | - | abrupt | 0.000 | 0.669 | 0.331 | [] | [0.0] | - |
| any | e | SrSn2As2 / Si | - | engineered | 0.000 | 0.669 | 0.331 | [] | [0.0] | - |
| any | e | SrSn2As2 / Si | - | dipole | 0.000 | 0.669 | 0.331 | [] | [0.0] | {'0': 0.196} |
| any | e | SrSn2As2 / In0.6Ga0.4As / GaAs / GaP / Si | 0.000 | abrupt | 0.000 | 0.123 | 0.337 | [2.1, 933.6, 6.0] | [0.0, 0.0, 0.0, 0.0] | - |
| any | e | SrSn2As2 / In0.6Ga0.4As / GaAs / GaP / Si | 0.000 | engineered | 0.663 | 0.006 | 0.324 | [2.5, 5.3, 30.0] | [0.0, 448.8, 252.1, 0.0] | - |
| any | e | SrSn2As2 / In0.6Ga0.4As / GaAs / GaP / Si | 0.000 | dipole | 0.663 | 0.007 | 0.325 | [8.0, 69.8, 2.1] | [0.0, 512.6, 176.3, 0.0] | {'0': 0.176, '1': 0.075, '2': 0.008, '3': 0.135} |
| any | h | SrSn2As2 / Si | - | abrupt | 0.000 | 0.669 | 0.331 | [] | [0.0] | - |
| any | h | SrSn2As2 / Si | - | engineered | 0.000 | 0.669 | 0.331 | [] | [0.0] | - |
| any | h | SrSn2As2 / Si | - | dipole | 0.000 | 0.669 | 0.331 | [] | [0.0] | {'0': 0.196} |
| any | h | SrSn2As2 / Ga0.8In0.2Sb / GaSb / Si0.5Ge0.5 / Si | 0.151 | abrupt | 0.000 | 0.617 | 0.382 | [90.9, 55.1, 39.6] | [0.0, 0.0, 0.0, 0.0] | - |
| any | h | SrSn2As2 / Ga0.8In0.2Sb / GaSb / Si0.5Ge0.5 / Si | 0.151 | engineered | 0.000 | 0.532 | 0.463 | [2.8, 4.7, 352.6] | [0.0, 967.9, 0.0, 614.7] | - |
| any | h | SrSn2As2 / Ga0.8In0.2Sb / GaSb / Si0.5Ge0.5 / Si | 0.151 | dipole | 0.590 | 0.080 | 0.312 | [9.9, 31.0, 10.7] | [0.0, 29.2, 0.0, 341.8] | {'0': 0.17, '1': 0.073, '2': 0.184, '3': 0.182} |
