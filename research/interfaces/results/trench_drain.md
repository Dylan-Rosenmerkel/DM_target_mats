# Holes leaving the silicon between trenches (scripts/trench_drain.py)

A field of 5 kV/cm moves the electrons of a film with 1e17 per cm3 by only 0.4 meV (kT at 55 K: 4.7 meV): they stay at the contact, and a caught hole is lost.

| plain ribs | touches at 55 K | holes that get out |
|---|---|---|
| 50 um deep, every 2.0 um | 8005 | 0 % |
| 20 um deep, every 0.5 um | 6404 | 0 % |
| 5 um deep, every 2.0 um | 80 | 0 % |
| 1.5 um deep, every 2.0 um | 7 | 40 % |

| ribs with boron | boron per cm3 | below the floor | pull of the CCD | middle against wall | hill at the foot | chance to touch a wall at 60 K | time to drain, 50 K / 60 K |
|---|---|---|---|---|---|---|---|
| 50 um deep, every 2.0 um | 2e+14 | 0.0 um | 1 kV/cm | -0.09 eV | 0 meV | 5e-08 | 10 us / 1 us |
| 50 um deep, every 2.0 um | 2e+14 | 0.0 um | 3 kV/cm | -0.09 eV | 0 meV | 5e-08 | 9 us / 1 us |
| 50 um deep, every 2.0 um | 2e+14 | 0.5 um | 1 kV/cm | -0.09 eV | 0 meV | 5e-08 | 9 us / 1 us |
| 50 um deep, every 2.0 um | 2e+14 | 1.0 um | 1 kV/cm | -0.09 eV | 0 meV | 5e-08 | 9 us / 1 us |
| 50 um deep, every 2.0 um | 5e+14 | 0.0 um | 1 kV/cm | -0.22 eV | 57 meV | 5e-19 | 156 ms / 2 ms |
| 50 um deep, every 2.0 um | 5e+14 | 0.0 um | 3 kV/cm | -0.22 eV | 0 meV | 5e-19 | 23 us / 3 us |
| 50 um deep, every 2.0 um | 5e+14 | 0.5 um | 1 kV/cm | -0.22 eV | 0 meV | 5e-19 | 22 us / 3 us |
| 50 um deep, every 2.0 um | 5e+14 | 1.0 um | 1 kV/cm | -0.22 eV | 0 meV | 5e-19 | 22 us / 3 us |
| 50 um deep, every 2.0 um | 8e+14 | 0.0 um | 1 kV/cm | -0.35 eV | 129 meV | 6e-30 | blocked / 3684 s |
| 50 um deep, every 2.0 um | 8e+14 | 0.0 um | 3 kV/cm | -0.35 eV | 23 meV | 6e-30 | 105 us / 8 us |
| 50 um deep, every 2.0 um | 8e+14 | 0.5 um | 1 kV/cm | -0.35 eV | 3 meV | 6e-30 | 35 us / 4 us |
| 50 um deep, every 2.0 um | 8e+14 | 1.0 um | 1 kV/cm | -0.35 eV | 0 meV | 6e-30 | 35 us / 4 us |
| 20 um deep, every 0.5 um | 5e+15 | 0.0 um | 1 kV/cm | -0.09 eV | 36 meV | 5e-08 | 3 ms / 74 us |
| 20 um deep, every 0.5 um | 5e+15 | 0.0 um | 3 kV/cm | -0.09 eV | 14 meV | 5e-08 | 48 us / 5 us |
| 20 um deep, every 0.5 um | 5e+15 | 0.5 um | 1 kV/cm | -0.09 eV | 0 meV | 5e-08 | 36 us / 4 us |
| 20 um deep, every 0.5 um | 5e+15 | 1.0 um | 1 kV/cm | -0.09 eV | 0 meV | 5e-08 | 36 us / 4 us |
