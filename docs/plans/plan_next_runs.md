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
| V5 | Charge yield: Ge, GaAs, Si self-check | Does the Si-calibrated cascade model (r = 3.15, E_th = 2.25 Eg) predict measured pair energies? | minutes | DONE: Ge 2.08 vs 2.96 eV (-30%; Klein-type -10%), GaAs 4.57 vs ~4.2 (+9%; Klein-type +17%); Fano 0.07-0.10. r*hw scaling changes little; threshold transfer is the main uncertainty. SrCd2Sb2 eps 1.9-2.6 eV (model to Klein-type) |
| V6 | SrSn2As2 relax stage regression (r2SCAN z) | Does the chain's relax stage reproduce the measured z as relax_variants.py did (As 0.013 A)? | ~30 min | later |
| V7 | `validate` stage on Si, Ge, GaAs at production settings | Same gaps as the T6 table (consistency of the generic gap code) | ~1 h each | later |

## G. Validation of the general DFT pipeline

| # | Run | Question | Status |
|---|---|---|---|
| G1 | QCDark2 (github.com/meganhott/QCDark2, installed with PySCF 2.14) | Code-to-code check | DONE for Si (`src/analysis/qcdark2_crosscheck.py`): rate codes agree to 0.0-1.7% on identical eps; Si rates vs DarkELF: QCDark2 0.98-1.07 (all masses light, <= 10 MeV heavy), ours 0.91-1.27; heavy >= 100 MeV QCDark2 1.6-1.7x (table to 47 1/A vs DarkELF 11, ours 5). CCDarkSens uses Lindhard screening with QCDark2: 0.64-0.71x RPA at 1 MeV |
| G1b | QCDark2 PySCF run for SrCd2Sb2 (input file, cc-pVTZ/ECP basis) | Independent eps for the new material | todo (cost unknown; Sr/Cd/Sb need ECP basis sets) |
| G4 | Large-q tail in the chain (ecut_resp up, or join a high-q model / QCDark2-style extended grid) | Heavy-mediator rates above ~100 MeV depend on q_max (Si: QCDark2 47 1/A gives 1.6-1.7x more than 5-11 1/A tables) | done 2026-10-25: IA tail (dmtargets.large_q), validated on QCDark2 (Ge/GaAs 1.02-1.05, Si 1.15-1.19). Earlier: SrCd2Sb2 ecut 100 eV (2026-10-24): heavy >=10 MeV +24-37% vs 50 eV, still q-limited (package k_edges stop 5.01 1/A must also go up) |
| G2 | GaAs response via the chain vs DarkELF's GaAs (Mermin) | RPA vs a model dielectric for a polar semiconductor | later |
| G3 | SOC in the response (narrow-gap / heavy targets) | Beyond the scissor: does SOC change the near-gap loss? (BSE+ SOC window exists, T5) | later |

## Science runs after validation
- SrSn2As2 ZPR resume (queued after V2).
- SrCd2Sb2 8x8x5 k-convergence.
- SrCd2Sb2 with the JHU CIF when available.
- The CCDarkSens likelihood scan for SrCd2Sb2 (needs ROOT).

## Integration-plan items (report latex/ccdarksens_integration_plan.tex, 2026-10-24)
| ID | Item | Status |
|---|---|---|
| I5 | Full C++ CCDarkSens scan for SrCd2Sb2 from the resolved scan template | done 2026-10-25 (ROOT via conda-forge) |
| I6 | Extend the Si source table (or use the cascade model) so rescaled P(n_e|E) does not saturate above 50*eps/3.8 eV | todo |
| I7 | Run check_material.py on every card before scans; store the JSON report next to the rate tables | todo |
| P3 | With the CCDarkSens team: adopt elf + patch 0001, expose qcdark2 `screening`, drop silent Si defaults | proposal |
| G4b | Semicore levels from our own DFT DOS (Cd 4d, Sr 4p) instead of literature values | queued (Q1): TB09/PBE underbind 3d by ~4 eV on Ge/Ga/As -> TB09 + 4.1+-0.6 eV |
| Y3 | Pair-energy uncertainty for SrCd2Sb2: joint fit on Si, Ge, GaAs, diamond, CdTe + leave-one-out (measurement still wanted) | queued (Q2) |

## Queue 3 (2026-10-25; scripts/queue/finished/run_queue3.sh, log ~/work/queue3.log; resumable)
| Q | Item | Cores | Status |
|---|---|---|---|
| Q1 | G4b semicore levels from TB09 DOS (Ge, GaAs, CdTe, SrCd2Sb2) | 1 | done: SrCd2Sb2 Cd 4d 11.0+-0.5, Sb 4d 32.2, Sr 4p 19.8+-1.5 eV; heavy rates -7-9%, card updated |
| Q2 | Y3 charge-yield transferability (joint fit + leave-one-out) | 1 | done: global r 19.6, Eth/Eg 1.6, rms 12%; LOO rms 19% (Ge -25%, CdTe -25%, diamond +23%); SrCd2Sb2 eps 1.96 eV (LOO 1.77-1.96) -> 1.96+-0.37 eV |
| Q3 | autorelax validation: Si, GaAs, SrSn2As2 (measured z), SrCd2Sb2 (specs/autorelax) | 4 | done 10-26: data/benchmarks/autorelax_validation.md |
| Q4 | G1b QCDark2 timing probe for SrCd2Sb2 (specs/qcdark2/SrCd2Sb2_probe.in) | 4 | stopped 10-27: not feasible on 4 cores. PBE SCF (def2-SVP+ECP, k 2^3) does not converge: 50 plain cycles in 38 min, 200 level-shifted cycles in 2 h (dE 4e-7 Ha, grad 6e-3); SrCd2Sb2 is nearly metallic in PBE and QCDark2 has no smearing. Needs a cluster run (or a hybrid/scissor-free functional); log data/benchmarks/qcdark2_srcd2sb2_probe_pyscf.log |
DFT code improvements and their status: docs/plans/dft_improvements.md.

## Lattice-relaxation upgrades (from docs/theory/lattice_relaxation_methods.md, 2026-10-25)
| ID | Item | Status |
|---|---|---|
| R1 | r2SCAN-trained MLIP pre-relax (PET-MAD-1.6; cross-check MACE-MATPES-r2SCAN-0, SevenNet r2SCAN) + MLIP-Hessian-seeded GPAW BFGS in autorelax; first measure MLIP lattice accuracy on Si/Ge/GaAs | proposed |
| R2 | Zero-point + thermal lattice expansion (QHA with MLIP phonons, phonopy) before comparing with room-temperature XRD | proposed |
| R3 | Structural uncertainty -> gap error bar (functional + MLIP-ensemble spread, finite-difference gap gradients) | proposed |
| R4 | r2SCAN-D4 via dftd4 + ASE SumCalculator (stress included) as an autorelax functional | proposed |

## Queue 4 (2026-10-27; scripts/queue/finished/run_queue4.sh + run_queue4b.sh, log ~/work/queue4.log; user order R2, R1, R4, tables)
| Item | Status |
|---|---|
| R2 zero-point + thermal lattice (src/dftkit/thermal_lattice.py, MACE-MATPES-r2SCAN QHA) | done: 0 K / 300 K: Si +0.10/+0.08%, GaAs +0.09/+0.17%, Ge +0.12/+0.27%, SrCd2Sb2 a +0.13/+0.46% c +0.10/+0.36%, SrSn2As2 a +0.13/+0.48% c +0.15/+0.39%; corrected comparison in data/benchmarks/autorelax_validation.md |
| R1 MLIP pre-relax (src/dftkit/mlip_prerelax.py, autorelax `mlip:`); checks: src/analysis/mlip_lattice_check.py, specs/autorelax/SrCd2Sb2_mlip.yaml | accuracy check done (MACE static: Si +0.16%, GaAs +0.79%, Ge -0.23%, SrCd2Sb2 a +1.32% c +0.14%, SrSn2As2 a +1.18% c -0.76%). Step-count test on SrCd2Sb2 r2SCAN: z 5 vs 4 DFT steps, cell 18 vs 12 (same final structure): no speedup when starting from the measured lattice, because MACE's minimum is no closer to the DFT minimum; keep it for structures without a measured lattice |
| R4 r2SCAN-D4 (autorelax functional `r2scan-d4`, dftd4) on SrCd2Sb2 and SrSn2As2 from the r2SCAN cells | done 10-27: static SrCd2Sb2 a +0.45% c +0.20%, SrSn2As2 a +0.53% c +0.25%; +300 K: a +0.9-1.0%, c +0.56-0.64% (data/benchmarks/autorelax_validation.md). SrSn2As2 run OOM-killed at step 14 (4 x 3.5 GB) and resumed |
| T3/T6 tables with the SrSn2As2 ZPR (-10.7 meV) | done 10-27: budget row 15 -> 5 meV, total 30 -> 27 meV, E_g^ind ~28+-27 meV |
ML environment: micromamba env 'mlip' (python 3.12, conda-forge CPU torch 2.14.1, mace-torch, phonopy 4.8.6). PET-MAD weights are not
downloadable here (Hugging Face blocked, 403); MACE-MATPES-r2SCAN-0 is used.

## Next steps (proposed 2026-10-27, after queue 4; order = suggested priority)
| # | Item | Why / what | Cost here |
|---|---|---|---|
| N1 | Measured structures of the JHU crystals (XRD/CIF) and the code/pseudopotentials/structure behind their r2SCAN plots | lattice and Sb/As heights are the largest remaining error source (+-0.5-1%, ~30 meV in the gap); explains their CB 0.1-0.2 eV above ours | ask JHU; then relax z at their lattice (autorelax, r2SCAN and r2SCAN-D4, ~6 h) and redo bands + response (~1 day) |
| N2 | SrCd2Sb2 gap shortfall (all SOC gaps 150-460 meV below 630 meV optical) | check the SOC magnitude (GPAW non-self-consistent vs QE fully relativistic r2SCAN/PBE), HSE06+SOC on a denser grid at r2SCAN z, G0W0@PBE (as for Si) if feasible; decide whether the measured 630 meV is optical/indirect | QE FR PBE+SOC ~3 h; HSE k6 ~1 day; G0W0 maybe cluster |
| N3 | ZPR convergence: SrSn2As2 3x3x3 supercell (135 atoms) and SrCd2Sb2 ZPR | 2x2x2 may underestimate; SrCd2Sb2 gap correction for the scissor | 3x3x3 r2SCAN+SOC probably cluster; SrCd2Sb2 2x2x2 (40 atoms) ~1 day here |
| N4 | Charge yield of SrCd2Sb2 | 19% leave-one-out error, missing physics (Ge vs diamond); a measured pair energy/Fano factor from JHU or a first-principles impact-ionization rate from our bands | ask JHU / ~days of code |
| N5 | CCDarkSens adoption (integration plan P3): elf backend upstream, screening key, remove silent Si defaults | needed for others to use the SrCd2Sb2 card | code + PR to CCDarkSens (ccdarksens branch untouched until asked) |
| N6 | Independent SrCd2Sb2 response (QCDark2) | cross-check of the GPAW response | cluster only |
| N7 | Re-run the SrCd2Sb2 response at a corrected structure | only after N1 | ~1 day |

## Week of 2026-10-28: one-command chain + limits (queues 5, 5b, 5c; all done)
| Item | Result |
|---|---|
| One command (dmchain stages large_q, limits; profile new_material) | done; GaAs end-to-end passes (lattice +0.06%, gap -8%, eps +4%) |
| Yield round 2 (DOS to 60 eV, golden-rule model) | done; LOO 19% -> 11.6%, realistic Fano; default |
| Near-threshold yield (narrow gaps) | OPEN: models differ 100x at 1 MeV for SrCd2Sb2; need measurement or QY data |
| SOC in the response (SrCd2Sb2) | estimate done: near-threshold JDOS x0.5-0.6; 1 MeV limits 1.5-1.8x weaker (variant) |
| Broadening (tetrahedron check, Si) | eta -> 0 validated within 0-30% >= 2 eV above the gap |
| k-convergence SrCd2Sb2 | 8x8x6 production (<= 2% at >= 1 MeV) |
| Next | yield near-threshold constraint; SOC variant as a chain option; LaTeX T10 write-up of this round |

