# autorelax validation (2026-10-26), src/dftkit/autorelax.py via specs/autorelax/*.yaml

Lattice errors against experiment (0 K DFT vs room-temperature data; no zero-point/thermal correction yet):

| Material | Measured | PBE | PBEsol | r2SCAN | Notes |
|---|---|---|---|---|---|
| Si | a 5.431 A | +0.82% | +0.14% | +0.35% | start 5.50 A |
| GaAs | a 5.653 A | +1.64% | +0.13% | +0.13% | start 5.75 A; r2SCAN needed the gentle-SCF retry |
| SrSn2As2 | a 4.204, c 26.728 A | a +1.65%, c +1.90% (V +5.3%) | a +0.22%, c -0.99% | a +0.89%, c +0.90% | positions at measured lattice: PBE 0.020, PBEsol 0.009, r2SCAN 0.007 A |
| SrCd2Sb2 | a 4.704, c 7.822 A (quoted) | - | a -0.07%, c -1.31% | a +0.90%, c +0.73% | z reproduces manual T7 relaxations to <= 0.002 A |

All runs: symmetry kept (Fd-3m, F-43m, R-3m, P-3m1), rattle test stable, basis rebuild converged in one extra cycle.
Pattern: PBEsol is best on simple semiconductors and the in-plane a of the Zintls but underestimates c by ~1%; r2SCAN gives the
best internal coordinates and the right c/a but a ~0.9% too large cell for the Zintls. Next: zero-point + thermal expansion (R2),
r2SCAN-D4 (R4), MLIP pre-relax (R1).
Fixes made during the validation: PAW datasets generated outside the MPI environment with semicore cores; BFGS cell maxstep 0.05
and resume from the lowest-energy frame (r2SCAN SrSn2As2 overshoot); one gentle-SCF retry (Mixer 0.05, 130% bands) and gentle SCF in
the rattle test (GaAs r2SCAN Fermi-level failures).

## With zero-point + thermal expansion to 300 K (R2, 2026-10-27; src/dftkit/thermal_lattice.py)

DFT static lattice x (1 + MACE-MATPES-r2SCAN quasi-harmonic shift to 300 K), against the room-temperature measurements:

| Material | Shift a / c at 300 K (MACE QHA) | PBE | PBEsol | r2SCAN |
|---|---|---|---|---|
| Si | +0.08% | a +0.90% | a +0.22% | a +0.43% |
| GaAs | +0.17% | a +1.81% | a +0.30% | a +0.30% |
| SrSn2As2 | +0.48% / +0.39% | a +2.14%, c +2.30% | a +0.70%, c -0.60% | a +1.37%, c +1.29% |
| SrCd2Sb2 | +0.46% / +0.36% | - | a +0.39%, c -0.95% | a +1.36%, c +1.09% |

The correction is +0.1-0.5%: it brings PBEsol's c of the Zintls closer (-1.0/-1.3% -> -0.6/-1.0%) but makes every r2SCAN lattice
larger (Zintls +1.1 to +1.4%). r2SCAN-D4 (R4, queued) should shrink it.

## r2SCAN-D4 (R4, 2026-10-27): Grimme D4 dispersion via dftd4, relaxed from the r2SCAN cells

| Material | r2SCAN-D4 static | r2SCAN-D4 + 300 K expansion | r2SCAN + 300 K | PBEsol + 300 K |
|---|---|---|---|---|
| SrCd2Sb2 | a +0.45%, c +0.20% | a +0.91%, c +0.56% | a +1.36%, c +1.09% | a +0.39%, c -0.95% |
| SrSn2As2 | a +0.53%, c +0.25% | a +1.01%, c +0.64% | a +1.37%, c +1.29% | a +0.70%, c -0.60% |

D4 shrinks r2SCAN's cells by ~0.4-0.6% in a and c, so c is now within +0.6% after the thermal correction and a within +0.9-1.0%.
No functional reaches 0.3% in both a and c for these Zintls: PBEsol is closer in a, r2SCAN-D4 in c and in the internal coordinates.
