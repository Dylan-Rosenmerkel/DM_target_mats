# First acceptor level (0/-) of substitutional impurities in Si (PBE, 64 atoms, In marker)

level = 0.039 + 0.865 x marker value, fitted to B, Al, Ga, In, Tl (rms 0.024 eV). Zn, Cu, Au are tests, not fitted. `dft/acceptor_levels.py`.

| X | marker level (eV) | calibrated (eV) | measured (eV) | optical - thermal (eV) | X-Si bond, neutral / charged (A) | abs. moment | cutoff (Ry) |
|---|---|---|---|---|---|---|---|
| B | -0.027 | 0.015 | 0.0444 | 0.000 | 2.096 / 2.096 | 0.00 | 60 |
| Al | 0.059 | 0.090 | 0.069 | 0.008 | 2.430 / 2.419 | 0.00 | 60 |
| Ga | 0.060 | 0.091 | 0.072 | 0.007 | 2.402 / 2.391 | 0.00 | 60 |
| In | 0.156 | 0.174 | 0.156 | 0.019 | 2.539 / 2.520 | 0.00 | 60 |
| Tl | 0.206 | 0.217 | 0.246 | 0.023 | 2.560 / 2.537 | 0.00 | 60 |
| Zn | 0.290 | 0.290 | 0.319 | 0.031 | 2.400 / 2.370 | 2.04 | 60 |
| Cd | 0.444 | 0.423 | - | 0.040 | 2.538 / 2.504 | 2.05 | 60 |

Change of D = E(X-) - E(X0) - V from 60 to 90 Ry (meV): Ga -38, Zn -38, Cd -35. Only differences between elements change a level. Largest force at 90 Ry in the 60 Ry geometry (eV/A): Ga 0.01, Zn 0.01, Cd 0.01.
