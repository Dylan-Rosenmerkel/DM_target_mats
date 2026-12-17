# Dark current of a graded Ge absorber on a p-channel Skipper CCD

e/pix/day, 15 um pixels; budget 1e-03 e/pix/day. Script: `scripts/dark_grade.py`.

n_i at 135 K: Si 3.1e-03 cm^-3, Ge 8.2e+04 cm^-3 (Eg 1.144 / 0.717 eV).

| layer | 135 K | 100 K | 77 K | T_max (budget) |
|---|---|---|---|---|
| Si bulk 675 um depleted, tau_g 10 ms | 2.0e-03 | 3.3e-11 | 4.1e-20 | 133 K |
| Ge absorber 1 um, quasi-neutral n 1e17, tau 1 us | 1.3e-06 | 7.8e-17 | 1.9e-28 | 150 K |
| SiGe grade 3 um depleted, tau 1 us | 4.5e+04 | 2.6e-01 | 3.1e-07 | 89 K |
| SiGe grade 3 um depleted, tau 1 ms | 4.5e+01 | 2.6e-04 | 3.1e-10 | 103 K |
| SiGe grade 10 um depleted, tau 1 ms | 1.5e+02 | 8.6e-04 | 1.0e-09 | 100 K |
