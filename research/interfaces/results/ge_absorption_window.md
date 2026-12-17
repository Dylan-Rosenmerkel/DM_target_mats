# Dark-photon absorption window opened by a thin Ge layer on a Si Skipper CCD (80 K)

One SENSEI-size CCD (9.2 cm2, 675 um Si, 1 g) for 1 yr; Ge layer 5 / 10 um (0.024 / 0.049 g). Every absorption gives one e-h pair, so this is a 1-electron search. Optical data: Si Franta 2017 (50/100 K, interpolated); Ge Nunley 2016 (300 K) shifted to 80 K (see script). Kappa below uses rho_DM 0.45 GeV/cc to match AxionLimits. Script: `scripts/ge_absorption_window.py`.

1-electron background: Si 1e-04 e/pix/day x 4.09e+06 pixels = 1.49e+05 events/yr; the depleted 3 um grade at 80 K (tau 100 ns) adds 2.8e-05 e/pix/day.

| m (eV) | alpha Si (1/cm) | alpha Ge (1/cm) | Im(-1/eps) Ge | kappa, Si alone, 3 ev | kappa, +5 um Ge, 3 ev | kappa, +5 um Ge, stat-limited | kappa, +5 um Ge, SENSEI-style | stellar | DM searches |
|---|---|---|---|---|---|---|---|---|---|
| 0.70 | 0 | 0 | 0.00e+00 | none | none | none | none | 2.1e-12 | - |
| 0.75 | 0 | 2.35 | 9.27e-07 | none | 5.71e-12 | 8.83e-11 | 1.44e-09 | 2.0e-12 | 1.2e-12 |
| 0.80 | 0 | 17.9 | 6.49e-06 | none | 2.16e-12 | 3.34e-11 | 5.46e-10 | 1.8e-12 | 2.2e-12 |
| 0.85 | 0 | 85.7 | 2.84e-05 | none | 1.03e-12 | 1.60e-11 | 2.61e-10 | 1.7e-12 | - |
| 0.90 | 0 | 4.96e+03 | 1.51e-03 | none | 1.42e-13 | 2.19e-12 | 3.58e-11 | 1.6e-12 | - |
| 1.00 | 0 | 8.08e+03 | 2.17e-03 | none | 1.18e-13 | 1.82e-12 | 2.99e-11 | 1.4e-12 | - |
| 1.10 | 0 | 1.17e+04 | 2.76e-03 | none | 1.05e-13 | 1.62e-12 | 2.65e-11 | 1.3e-12 | - |
| 1.15 | 0.068 | 1.37e+04 | 3.04e-03 | 2.88e-12 | 9.96e-14 | 1.54e-12 | 2.52e-11 | 1.2e-12 | - |
| 1.20 | 0.83 | 1.68e+04 | 3.51e-03 | 8.49e-13 | 9.23e-14 | 1.43e-12 | 2.33e-11 | 1.2e-12 | - |
| 1.30 | 40 | 2.19e+04 | 4.08e-03 | 1.28e-13 | 7.15e-14 | 1.11e-12 | 1.81e-11 | 1.1e-12 | 3.8e-11 |
| 1.50 | 4.6e+02 | 3.39e+04 | 4.96e-03 | 4.19e-14 | 3.69e-14 | 5.71e-13 | 9.34e-12 | 9.2e-13 | 1.4e-11 |

Columns: 3 ev = background-free, 3 events; stat-limited = 1.64 sqrt(B) with the background rate known exactly (e.g. from a Ge-free reference CCD); SENSEI-style = all observed 1-electron events counted as signal (B + 1.28 sqrt(B)). The 10 um layer gives kappa smaller by sqrt(2).

ALP (axio-electric), 5 um Ge, 1 CCD-yr, 3 events, at 1.0 eV: g_ae = 1.2e-09 (Si alone: none); red-giant bound 1.3e-13. A gram-scale target does not reach the stellar ALP bound here.
