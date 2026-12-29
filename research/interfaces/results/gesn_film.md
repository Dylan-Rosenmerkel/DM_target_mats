# Germanium-tin film as absorber (scripts/gesn_film.py)

gain = existing limit / projected limit in kappa, one CCD-year, as in cufes2_reach.md

Doping 1e17 / 1e18 per cm3 moves the absorption edge up by 22 / 103 meV: keep it near 1e17.

| film | lifetime | film alone meets the dark goal below (depleted / n-type 1e17) | holes collected at 50 K | gain at 0.6 / 0.8 / 1.0 eV | best gain (at eV) |
|---|---|---|---|---|---|
| flat 1 um | 0.1 ns | 47 / 52 K | 15 % | x0.4 / x0.3 / x0.2 | x0.4 (0.58) |
| flat 1 um | 1 ns | 49 / 54 K | 45 % | x0.7 / x0.5 / x0.4 | x0.7 (0.58) |
| flat 1 um | 10 ns | 51 / 57 K | 87 % | x0.9 / x0.7 / x0.5 | x1.0 (0.58) |
| flat 3 um | 0.1 ns | 47 / 52 K | 5 % | x0.4 / x0.3 / x0.2 | x0.4 (0.58) |
| flat 3 um | 1 ns | 48 / 54 K | 15 % | x0.7 / x0.5 / x0.4 | x0.7 (0.58) |
| flat 3 um | 10 ns | 50 / 57 K | 47 % | x1.2 / x0.9 / x0.6 | x1.2 (0.58) |
| 0.2 um on trench walls (50 um deep, every 2 um) | 0.1 ns | 46 / 52 K | 64 % | x2.6 / x1.8 / x1.3 | x2.7 (0.56) |
| 0.2 um on trench walls (50 um deep, every 2 um) | 1 ns | 47 / 54 K | 94 % | x3.2 / x2.2 / x1.6 | x3.3 (0.56) |
| 0.2 um on trench walls (50 um deep, every 2 um) | 10 ns | 49 / 57 K | 99 % | x3.3 / x2.3 / x1.6 | x3.4 (0.56) |

Contact (level +0.08 to +0.12 eV, conduction band at 0.47 eV): 64 to 71 K; with the worst possible interface defects 44 K.
