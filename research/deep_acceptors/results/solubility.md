# Solubility of acceptors in Si from formation energies (PBE, 64 atoms, relative to indium)

`dft/solubility.py`. N = 2.7e17 cm-3 (In) x exp(-(E_sub - E_sub(In)) / kT); a factor ~10 uncertainty. Interstitial atoms are fast diffusers and not acceptors: E_int below E_sub means that most of X does not act as an acceptor.

N is the value next to the liquid metal. Zn, Cd, Hg and Mg boil below 1550 K: N needs the vapour pressure p in a sealed tube, and falls to N / p at 1 atm.

| X | substitutional (eV) | interstitial (eV) | N at 1350 K (cm-3) | N at 1550 K (cm-3) | p at 1350 K (atm) | N at 1350 K and 1 atm |
|---|---|---|---|---|---|---|
| Ga | 0.84 | - | 3.2e+20 | 1.3e+20 | - | 3.2e+20 |
| Au | 1.35 | 2.66 | 4.0e+18 | 2.8e+18 | - | 4.0e+18 |
| In | 1.66 | 4.49 | 2.7e+17 | 2.7e+17 | - | 2.7e+17 |
| Zn | 1.73 | 2.14 | 1.5e+17 | 1.6e+17 | 4.4 | 3.3e+16 |
| Cu | 1.90 | 1.50 | 3.5e+16 | 4.5e+16 | - | 3.5e+16 |
| Be | 1.96 | 2.40 | 2.1e+16 | 2.9e+16 | - | 2.1e+16 |
| Hg | 2.19 | 3.99 | 2.7e+15 | 4.9e+15 | 411.4 | 6.6e+12 |
| Cd | 2.29 | 3.66 | 1.2e+15 | 2.3e+15 | 14.2 | 8.1e+13 |
| Ag | 2.33 | 2.60 | 8.7e+14 | 1.8e+15 | - | 8.7e+14 |
| Mg | 2.41 | 2.29 | 4.3e+14 | 9.8e+14 | 0.9 | 4.3e+14 |

## Interstitial X as a donor

Share of X on silicon sites (acceptors), with the Fermi level EF above the valence top. +-0.3 eV on the charged energies, i.e. a factor ~10 on the ratio.

| X | q | E_int(q) at EF = 0 (eV) | share at 1550 K, EF = 0.15 | EF = 0.33 (intrinsic) | EF = 0.5 |
|---|---|---|---|---|---|
| Cu | 1+ | 1.00 | 0.00 | 0.02 | 0.06 |
| Be | 2+ | 1.98 | 0.93 | 0.99 | 1.00 |
| Mg | 2+ | 1.34 | 0.00 | 0.06 | 0.39 |
| Zn | 2+ | 1.99 | 0.95 | 0.98 | 0.99 |
| Cd | 2+ | 3.10 | 1.00 | 1.00 | 1.00 |
| Hg | 2+ | 4.04 | 1.00 | 1.00 | 1.00 |
