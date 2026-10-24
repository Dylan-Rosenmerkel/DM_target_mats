# Next runs (plan 2026-10-24): chain validation and pipeline validation

Queue: `~/work/run_next.sh` (log `~/work/run_next.log`) waits for the running SrCd2Sb2 ecut 100 eV chain, then runs V1, V2 and resumes
the SrSn2As2 ZPR. Cheap checks (V5) run immediately on one core. Every dmchain run resumes from cached stages after an interruption.

## V. Validation of the chain (dmchain -> CCDarkSens inputs)

| # | Run | Question | Cost | Status |
|---|---|---|---|---|
| V0 | SrCd2Sb2 `specs/SrCd2Sb2_ecut100.yaml` (response cutoff 50 -> 100 eV) | Is the heavy-mediator rate above a few MeV converged in \|q+G\|? (50 eV gives zero above 3.6 1/A) | ~4-6 h, 4 cores | running |
| V1 | Si `specs/Si.yaml` (DarkELF recipe: TB09 8^3, 100 eV, eta 0.05 -> 0) | Does the full chain (package + elf backend) reproduce DarkELF's Si table and rates, with no hand steps? Regression for every future code change | ~2 h | queued |
| V2 | Ge `specs/Ge.yaml` (TB09 8^3 with semicore Ge 3d, gap 0.67) | Second material against DarkELF's Ge table; tests semicore setups in the response | ~3-4 h | queued |
| V3 | Si/Ge k-convergence (12^3) | Is 8^3 enough for the lowest masses? (Si: 12^3 changed rates by <= 5% at finite eta) | ~6 h each | later |
| V5 | Charge yield: Ge, GaAs (`--only structure,ionization`), Si self-check | Does the Si-calibrated cascade model (r = 3.15, E_th = 2.25 Eg) predict measured pair energies (Ge 2.96 eV, GaAs ~4.2 eV) and Fano factors (~0.11-0.13)? | minutes | running |
| V6 | SrSn2As2 relax stage regression (r2SCAN z) | Does the chain's relax stage reproduce the measured z as relax_variants.py did (As 0.013 A)? | ~30 min | later |
| V7 | `validate` stage on Si, Ge, GaAs at production settings | Same gaps as the T6 table (consistency of the generic gap code) | ~1 h each | later |

## G. Validation of the general DFT pipeline

| # | Run | Question | Status |
|---|---|---|---|
| G1 | QCDark2 for Si, then SrCd2Sb2 | Independent code (PySCF, Gaussian basis) for eps(q, omega): code-to-code check of our GPAW response | needs the QCDark2 source (not on PyPI) |
| G2 | GaAs response via the chain vs DarkELF's GaAs (Mermin) | RPA vs a model dielectric for a polar semiconductor | later |
| G3 | SOC in the response (narrow-gap / heavy targets) | Beyond the scissor: does SOC change the near-gap loss? (BSE+ SOC window exists, T5) | later |

## Science runs after validation
- SrSn2As2 ZPR resume (queued after V2).
- SrCd2Sb2 8x8x5 k-convergence.
- SrCd2Sb2 with the JHU CIF when available.
- The CCDarkSens likelihood scan for SrCd2Sb2 (needs ROOT).
