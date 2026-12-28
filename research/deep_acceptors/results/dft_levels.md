# First acceptor level (0/-) of substitutional impurities in Si (PBE, 64 atoms, In marker)

level = 0.039 + 0.864 x marker value, fitted to B, Al, Ga, In, Tl (rms 0.024 eV). Be, Zn, Cu, Ag, Au are tests, not fitted. `dft/acceptor_levels.py`.

| X | marker level (eV) | calibrated (eV) | measured (eV) | optical - thermal (eV) | X-Si bond, neutral / charged (A) | abs. moment | cutoff (Ry) |
|---|---|---|---|---|---|---|---|
| B | -0.027 | 0.016 | 0.0444 | 0.000 | 2.096 / 2.096 | 0.00 | 60 |
| Ga | 0.059 | 0.090 | 0.072 | 0.007 | 2.402 / 2.391 | 0.00 | 90 |
| Al | 0.059 | 0.090 | 0.069 | 0.008 | 2.430 / 2.419 | 0.00 | 60 |
| Be | 0.148 | 0.168 | 0.191 | 0.010 | 2.244 / 2.227 | 1.99 | 90 |
| In | 0.156 | 0.174 | 0.156 | 0.019 | 2.539 / 2.520 | 0.00 | 90 |
| Tl | 0.206 | 0.217 | 0.246 | 0.023 | 2.560 / 2.537 | 0.00 | 60 |
| Zn | 0.288 | 0.289 | 0.319 | 0.031 | 2.400 / 2.370 | 2.04 | 90 |
| Cu | 0.399 | 0.384 | 0.43 | 0.021 | 2.320 / 2.299 | 1.02 | 90 |
| Mg | 0.430 | 0.411 | - | 0.043 | 2.564 / 2.526 | 2.07 | 90 |
| Cd | 0.445 | 0.424 | - | 0.040 | 2.538 / 2.504 | 2.05 | 90 |
| Hg | 0.464 | 0.441 | - | 0.037 | 2.516 / 2.485 | 2.05 | 90 |
| Ag | 0.546 | 0.511 | 0.625 | 0.029 | 2.459 / 2.436 | 1.03 | 90 |
| Au | 0.560 | 0.523 | 0.62 | 0.026 | 2.425 / 2.406 | 1.02 | 90 |

Change of D = E(X-) - E(X0) - V from 60 to 90 Ry (meV): In -37, Ga -38, Zn -38, Cd -35, Cu -37, Au -38, Ag -37, Hg -38, Be -37, Mg -41. Only differences between elements change a level. Largest force at 90 Ry in the 60 Ry geometry (eV/A): In 0.01, Ga 0.01, Zn 0.01, Cd 0.01, Cu 0.02, Au 0.01, Ag 0.01, Hg 0.01, Be 0.01, Mg 0.01.
