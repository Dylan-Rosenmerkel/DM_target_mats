# Validation status of the DFT → loss function → DM-rate pipeline

_2026-10-18. One-page summary; details in LaTeX technical report T6 (`latex/parts/T6_validation_semiconductors.tex`) and T3/T5.
"Validated" = checked against published data/experiment to the stated tolerance. "Provisional" = result exists but an input is
under suspicion. "Pending" = job queued or running, no result yet._

## Validated

| What | Against | Tolerance reached | Data |
|---|---|---|---|
| Rate code (`rates.py`, `halo.py`) | DarkELF on the same loss-function tables (Si, Ge GPAW; GaAs Mermin), 0.5 MeV–1 GeV, heavy+light, 2 halos | totals ≤ 2.6 % (Si), ≤ 4.3 % (Ge), ≤ 0.2 % (GaAs); ≥2e⁻ ≤ 1.5 %; Q bins ≤ 5 % (m ≥ 3 MeV). Residuals = DarkELF quadrature where tested. **No bug.** | `data/benchmarks/darkelf_rate_check{,_Si,_Ge,_GaAs}.json`, [rate_validation_darkelf.md](rate_validation_darkelf.md) |
| Band shapes, 9 semiconductors (PBE+SOC, r²SCAN+SOC; TB09 grid points) | photoemission/optical critical points, Cohen–Bergstresser EPM | valence bands ≲ 0.1–0.2 eV; Si VB width −12.55 (r²SCAN) vs −12.5 ± 0.3 eV; conduction valley order right in r²SCAN (Ge L/Γ degenerate) | `data/benchmarks/bands/*`, `expt_critical_points.json`, figs `latex/figures/V_bands_<MAT>.*` |
| Gaps after QE SOC correction | measured low-T gaps | TB09: Si 1.236, Ge 0.731, GaAs 1.572 eV vs 1.17 / 0.744 / 1.519 (+66 / −13 / +53 meV). r²SCAN orders all normal semiconductors right but is 0.2–0.6 eV low; PBE inverts Ge, InSb, InAs, GaSb, PbTe | `data/benchmarks/soc_correction.json`, `bench_<MAT>_<xc>.json` |
| GPAW non-self-consistent SOC | QE fully-relativistic PBE+SOC | Si/Ge/GaAs/In/As/Sb/Sn: ≤ 37 meV (SrSn₂As₂ 5–9 meV); **fails for Pb/Bi** (PbTe +281, Bi₂Se₃ −160 meV) → additive correction | `soc_correction.json`, `data/benchmarks/qe_soc/` |
| TB09 ground states used for SrSn₂As₂ and the gap benchmark | Fermi-level sanity (unphysical-SCF audit) | all normal: benchmark E_F 4.7–6.8 eV, SrSn₂As₂ 7.06–7.09 eV | `data/benchmarks/logs/`, `dft/SrSn2As2/runs/tb09/*.txt` |

Zero-point renormalisation: measured gaps include it (Si −62 to −64 meV, GaAs −57 ± 29 meV, as quoted by Zacharias & Giustino,
Phys. Rev. Research 2, 013357 (2020); Ge: literature value to be added). Static targets: Si ≈ 1.23 eV, GaAs ≈ 1.58 eV, which TB09
matches to ≲ 10 meV (TB09 was fitted to measured gaps, so do not over-read this).

## Provisional

| What | Result | Why provisional | Data |
|---|---|---|---|
| Our Si loss function (TB09 + scissor, RPA + LFE, 8³, 70 bands, η = 0.1 eV) vs DarkELF's table | windows above 5 eV within −5…+10 %; plasmon peak within 1.7 eV (≤ 1 eV for \|k\| ≥ 0.47 Å⁻¹); rates 6–19 % for m ≥ 10 MeV; Q2/Q3 ≤ 12 % | the TB09 ground state had E_F = −210 054 eV (gap 1.254 eV and ELF look normal: constant offset?). Clean reruns queued | `data/benchmarks/elf_repro_Si*.json`, `data/benchmarks/elf_repro/`, fig `V_elf_repro_Si` |
| Near-threshold broadening effect | 1 MeV rate / DarkELF = 2.8 / 4.2 / 7.1 (heavy), 4.0 / 6.8 / 12.3 (light) for η = 0.05 / 0.1 / 0.2 eV; ≈ 1.3 at η → 0 | same ground state | same |
| Consequence for SrSn₂As₂ (plan B6) | full DFT ELF (η = 0.1 eV) used from 0.3–1 eV up may be inflated near its lower edge → light-mediator reach at ≳ 1 MeV may be optimistic | depends on the Si result above | T5 limitations |

Tetrahedron integration was tried and failed: GPAW refuses a scissor with the tetrahedron integrator ("no band gap" assertion,
`data/benchmarks/elf_repro/run.log`); η → 0 extrapolation is the working route.

## Pending (no results yet)

- HSE06(+SOC) with QE: Si n_q = 4, then GaAs, Ge (queued behind ZPR; memory). The Si n_q = 2 value, 1570 meV
  (`data/benchmarks/hse/qe_hse_Si_nq2.json`), is **unconverged and suspect**.
- G₀W₀@PBE Si (GPAW, official setups). Only a 3³-k smoke test of the workflow exists (`data/benchmarks/gw/g0w0_Si_smoke.json`); not a result.
- Si loss-function reruns (8³ at η = 0.05/0.1/0.2 eV, 12³) with the Fermi-level check; Ge with DarkELF's recipe; rates from our own Si/Ge ELF (plan A5/A6).
- QE self-consistent SOC band paths for PbTe, SnTe, Bi₂Se₃, InSb, GaSb (A4); scissored curves on the band plots (A1).
- SrSn₂As₂: ZPR with new force constants (old 2³-grid FC gave imaginary modes, min −8.5 THz, `dft/SrSn2As2/runs/zpr/zpr_SrSn2As2.json`);
  HSE06+SOC at Γ/ring/L (B3); matched-settings comparisons (B1, needs JHU structure); full-path direct-DFT bands (B2); Z₂ (B5).

## Known gaps in the references

Not sourced: Ge valence-band width, GaAs valence-band bottom, SnTe gap (0.18 eV "to verify"), PbTe 0.19 eV citation, Bi₂Se₃ gap
source; Ge ZPR. The Ge gap is 0.744 eV in `gap_benchmark.py` but 0.78 eV (L, van Schilfgaarde) in the T6 key-energy table.

Plan: [docs/plans/plan_improvements.md](../plans/plan_improvements.md). Robustness lessons: T6, Sec. "Lessons for robustness".
