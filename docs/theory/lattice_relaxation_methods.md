# Fast and accurate lattice relaxation: methods review and plan for `dftkit.autorelax`

*Literature/web review, 25 Oct 2026. Scope: SrSn2As2 and SrCd2Sb2 (CaAl2Si2-type, P-3m1, 5 atoms per cell, free parameters a, c, z(Sn/Cd), z(As/Sb)), plus Si, Ge, GaAs. Toolchain: GPAW 26.7 PW-PAW, ASE 3.29, 4 CPU cores, no GPU. Numbers come from the cited papers and leaderboard files. Where I could not check a number in a primary source, I say so.*

---

## (a) Executive summary

**Separate two targets.**
1. **Numerical target.** Reproduce the converged DFT minimum to about 0.005 Å and 0.05%. This only needs a better optimizer and convergence control. MLIPs make it faster but cannot replace the final DFT step.
2. **Physical target.** Match experiment to 0.1–0.3%. This is at or below the intrinsic accuracy of the best semilocal functionals. After zero-point correction, PBEsol and SCAN reach a mean absolute relative error (MARE) of about 0.6% on 44 solids (Tran 2016). Getting below that systematically requires (i) a good functional, (ii) zero-point and thermal corrections, and (iii) an honest error bar. A cheaper relaxer does not help here.

Our cells have only 4 free structural parameters. Wall time is therefore set by the number of DFT force/stress evaluations, each with its SCF and Pulay re-basis cycles, not by the optimizer's algebra.

**Top 3 actions (ranked by value per unit effort):**

| # | Action | Expected effect | Effort |
|---|---|---|---|
| 1 | **Stage 0: pre-relax with an r2SCAN-trained universal MLIP, then DFT-polish with BFGS seeded by the MLIP Hessian.** Primary model: PET-MAD-1.6 (`upet`, all-electron r2SCAN). Cross-checks: MACE-MATPES-r2SCAN-0 and SevenNet-Omni (`modal='matpes_r2scan'`). Start the GPAW r2SCAN/PBEsol polish from the MLIP minimum, with the MLIP's generalized (positions + cell) Hessian as the BFGS initial Hessian. | Start point already within ~0.3–1% of the r2SCAN minimum. Polish converges in ~3–6 DFT force+stress evaluations instead of ~15–30. **Estimated 3–5× wall-time saving per functional** (M3GNet pre-relaxation alone gave 2.97× in CPU time; Chen & Ong 2022). | ~1 day. Pure Python, CPU only, 5-atom cells relax in seconds. |
| 2 | **Stage 2: zero-point and thermal lattice correction, with phonons from the same MLIP** (quasi-harmonic approximation (QHA) on a small (a, c) grid with phonopy; take Δa(T), Δc(T) from the MLIP and add them to the static DFT values). | Removes a systematic 0.1–0.3% (Si/Ge/GaAs) to roughly 0.3–0.6% (soft, layered Zintl, estimated) offset between 0 K DFT and room-temperature XRD. This is about as large as the PBEsol–r2SCAN difference. | ~1–2 days. Minutes of CPU per material. |
| 3 | **Stage 3: structural uncertainty propagated to gaps.** σ(a, c, z) comes from the spread over functionals (PBEsol / r2SCAN / r2SCAN-D4), the MLIP committee spread, and optionally a mBEEF ensemble E(a, c) map. The gap error is σ_Eg² = gᵀΣg, with gap gradients g from 4 finite-difference band calculations. | A defensible error bar on gaps and loss functions. For SrCd2Sb2, dEg/dz(Sb) ≈ 30 meV / 0.018 Å ≈ 1.7 eV/Å, so σz = 0.005 Å gives ≈ 8 meV. | ~1 day. ~10 extra single points. |

**Not recommended for us:**
- vdW-DF-type nonlocal functionals (optB86b-vdW, rev-vdW-DF2, BEEF-vdW) for **cell** relaxation. In this GPAW build the built-in vdW-DF kernel raises `NotImplementedError` for stress, and libvdwxc is not compiled in.
- HSE cell relaxations: about 50× the cost, and HSE06 lattices are PBE-like (≈1.1% MARE).
- Fine-tuning a foundation model as the first step. It helps only once Stage 0/1 shows that the MLIP–GPAW offset matters (Section 2).

---

## (b) Findings

### 1. Universal MLIPs (foundation models)

**Accuracy against their own DFT labels (all PBE/PBE+U unless noted).**
- **Loew et al. 2024 (MDR phonon benchmark, ~10k semiconductors).** Volume MAE vs PBE after relaxation, in Å³/atom: M3GNet 0.516, CHGNet 0.518, MACE-MP-0 0.392, SevenNet-0 0.283, MatterSim-v1 0.244, ORB(v2) 0.082, eqV2-M 0.084. For scale, |PBE − PBEsol| itself is 1.283. Relaxation failure rates are 0.1% for the conservative models and 0.8% for non-conservative ORB-v2/eqV2.
  - The non-conservative models (forces not equal to −∇E) gave the best geometries but **unphysical phonons**. MatterSim-v1 had the best phonons.
  - At a typical ~20 Å³/atom, 0.08 Å³/atom is 0.4% in volume, or ≈0.13% in lattice constant.
- **Loew et al. 2025 (uMLIPs under pressure).** Volume MAE vs PBE at 0 GPa, in Å³ (per atom, as I read their Fig. 2): ORB-v3-conservative-inf 0.05, eSEN-30M-OAM 0.09, SevenNet-MF-OMPA 0.11, DPA3-v1 0.11, GRACE-2L-OAM 0.12, MACE-MPA-0 0.22, MatterSim-v1 0.23.
- **Matbench Discovery** (repo snapshot 19 Oct 2026). Top of the leaderboard by F1: EquiformerV3+DeNS-OAM 0.912, TECE-OAM 0.91, Prophet-OAME 0.91, EquFlashV2 0.91, GRACE-3L-OAM-L 0.905, PET-OAM-XL 0.904, eSEN-30M-OAM 0.902; ORB v3 0.887, SevenNet-Omni-i12 0.887, MACE-MPA-0 0.836, MatterSim-v1-5M 0.838.
  - The geometry metric is a *normalized* StructureMatcher RMSD (unitless), ≈0.058–0.075 for top models. It is dominated by outliers and is **not** a lattice-constant metric.
  - The phonon/thermal-conductivity metric κ_SRME (lower is better) is best for Prophet-OAME (0.065), TECE (0.093), EquFlashV2 (0.094), EquiformerV3 (0.118), PET-OAM-XL (0.119), GRACE-3L-OAM-L (0.121). eqV2-M and ORB-v2 are ≈1.7, i.e. bad.

**The PBE inheritance problem (most important for us).** Every model above reproduces PBE(+U). It therefore inherits PBE's ~+1% lattice overestimate: PBE MARE is 1.2% and the mean error is +0.056 Å on 44 solids (Tran 2016). This is the same "PBE overestimates ~1%" we already see.
- On top of that, older models have **systematic PES softening**: curvature is underpredicted, giving too-soft phonons and elastic constants (Deng et al. 2024). The cause is near-equilibrium-biased training data. Deng et al. showed it can be corrected by fine-tuning on **a single** extra data point.
- Softening matters less for the *location* of the minimum than for curvature. It does matter for (i) the Hessian used to seed DFT and (ii) QHA.

**r2SCAN-trained models (what we want).**

| Model | Training data / level | pip / ASE | Notes |
|---|---|---|---|
| **PET-MAD-1.6** (s, m, xs) | MAD-1.6, 102 elements, *all-electron r2SCAN*, curated (Malosso et al. 2026) | `pip install upet`; `upet.ase.UPETCalculator(model="pet-mad-s", version="1.6.0", device="cpu")` | Small and CPU-friendly. Built-in shallow-ensemble uncertainty. All-electron labels avoid one layer of PAW-setup mismatch. |
| **MACE-MATPES-r2SCAN-0** | MatPES r2SCAN (~400k structures sampled from MD; Kaplan et al. 2025), fine-tuned from OMAT | `pip install mace-torch` (≥0.3.10); `mace_mp(model="mace-matpes-r2scan-0", device="cpu", default_dtype="float64")` | Medium size, fine on CPU. Conservative (forces = −∇E). |
| **SevenNet-Omni** (also -i8, -i12) | 15 datasets, multi-task; `matpes_r2scan` and `mp r2scan` tasks (Kim et al. 2025) | `pip install sevenn`; `SevenNetCalculator('7net-omni', modal='matpes_r2scan')` | Only 0.5% r2SCAN data, but reported to transfer r2SCAN energetics well. |
| TensorNet-PES-MatPES-r2SCAN-2025.2 | MatPES r2SCAN | `pip install matgl`; `matgl.load_model("TensorNet-PES-MatPES-r2SCAN-2025.2")` + `PESCalculator` | Fastest option. Lower accuracy class. |
| MACE-MH-1 (multi-head) | OMAT/OMOL/OC20/MatPES | `mace_mp(model="mh-1", head=...)` | Head names: check the HF card (could not fetch). |
| Matlantis PFP v8 | r2SCAN | Commercial | Not usable here. |
| MP-ALOE model | ~1M r2SCAN, off-equilibrium (Kuner et al. 2025) | Dataset public | Useful for fine-tuning data. |

**Accuracy against experiment.**
- **Kellner et al. 2026 (PET-UAFD).** Lattice-constant RMSE on the Tran 44-solid set (Å):
  - PET trained on PBE: 0.08 (identical to DFT-PBE, 0.08).
  - PET-PBEsol: 0.03.
  - PET-r2SCAN: 0.03.
  - PET-r2SCAN-D3: 0.03.

  So **an r2SCAN- or PBEsol-trained MLIP already reaches functional-level lattice accuracy (≈0.6–0.7%) against experiment.** The paper also releases the experiment-calibrated PET-UAFD ensemble, with per-prediction uncertainty against *experiment*, via `upet`. This is the most directly relevant uncertainty tool found.
- **UniFFBench (Mannan et al. 2025)** finds a "reality gap" for minerals at finite temperature in MD: density errors of the best PBE-trained models exceed the 2–3% practical threshold. This supports not using PBE-trained models as final answers.

**Model notes.**
- **UMA (Meta; Wood et al. 2025)**: `pip install fairchem-core`, `FAIRChemCalculator(pretrained_mlip.get_predict_unit("uma-s-1p1", device="cpu"), task_name="omat")`. Very accurate against PBE, but the weights are gated on Hugging Face and the `omat` task is PBE+U (VASP 54).
- **ORB v3 (`orb-models`)**: use the **conservative** variants (`orb_v3_conservative_inf_omat`) for anything phonon-related.
- **eqV2/eSEN (OMat24)**: large models, slow on CPU, PBE.
- **GRACE (`tensorpotential`, TensorFlow)** and **DPA-3**: good, but PBE and heavier dependency stacks.
- **MatterSim-v1 (`mattersim`)**: best PBE phonons in the MDR test. A good choice for QHA if we stay at PBE.

**CPU feasibility.** For a 5-atom cell, any of these models needs ~10–200 ms per energy+force+stress call on 4 cores (Loew 2024: M3GNet fastest; MACE and eqV2 slowest). A full symmetry-constrained relaxation takes seconds. A phonopy supercell set (~2–10 displacements × 80–300 atoms) takes seconds to minutes. GPU is unnecessary.

**Recommended pre-relax workflow and speedup.**
1. Relax the experimental (or MP) structure with PET-MAD-1.6 r2SCAN under FixSymmetry + FrechetCellFilter. Use fmax 1e-3 eV/Å and stress 1e-4 eV/Å³, in float64.
2. Repeat with MACE-MATPES-r2SCAN-0 and 7net-omni(r2SCAN). The committee spread is an early warning of extrapolation.
3. Compute the MLIP generalized Hessian at the minimum and pass it as `H0` to the DFT BFGS (snippet in (c)).

The DFT then starts within the "MLIP-to-GPAW" offset: VASP/FHI-aims vs GPAW setups, plus the MLIP fit error. Expect roughly 0.2–1% in a, c and ~0.01 Å in z. With a near-correct Hessian, BFGS converges almost quadratically from there. A conservative estimate is 3–6 DFT gradient evaluations to fmax 0.005 eV/Å and 0.01 GPa, against the default α = 70 eV/Å² identity Hessian. **Combined with the reduced number of Pulay re-basis cycles, expect 3–5× per functional.** This estimate is mine; the only published end-to-end number I found is the M3GNet 2.97× CPU-time ratio.

### 2. Fine-tuning and Δ-learning on our own DFT

- **Why fine-tune at all?** Only to remove the *systematic* MLIP-vs-GPAW offset, so that the MLIP itself can be used for QHA, MD or alloy/strain scans at our exact DFT settings. For the relaxation alone, Hessian-seeding (Section 1) already reaches the DFT minimum without fine-tuning.
- **Softening fix.** Deng et al. 2024 show that one to a few off-equilibrium DFT points remove most of the systematic curvature underestimate.
- **Strategy.** Tompa, Varga-Umbrich, Batatia 2026 compared seven fine-tuning strategies in MACE: naive, two layer-freezing variants, LoRA, multihead replay, pseudolabelled replay, and replay+LoRA. The prerequisites mattered more than the strategy: a good base model, correct E0 re-estimation (essential when switching DFT codes, since GPAW energy references differ from VASP), and sensible hyperparameters. Multihead/replay strategies avoid catastrophic forgetting. Loew 2025 also notes forgetting with plain fine-tuning.
- **Practical recipe (CPU, ≤1 h).**
  - Data: 20–60 GPAW r2SCAN single points. Use ±2% strains on a and c, rattles of 0.02–0.05 Å, and the relaxation trajectory frames we already write.
  - Training: `mace_run_train --foundation_model=<matpes-r2scan model> --multiheads_finetuning=True --E0s=estimated ...`. `upet` and `sevenn` have equivalent fine-tuning interfaces.
  - Active learning: add the configurations where the committee (PET-MAD shallow ensemble or MACE/7net disagreement) is largest.
- **Δ-learning, cheapest form.** For a 4-parameter problem the most efficient Δ-model is analytic. Fit the *difference* (DFT − MLIP) in forces and stress to a linear model in the symmetry-adapted displacements, using the 1–3 DFT points from the polish. This amounts to a quasi-Newton step with the MLIP Hessian, which is the Section 1 workflow. A general Δ-MLIP (a small MACE/ACE trained on E_DFT − E_MLIP) is only worth it if we later need MD or many strained configurations.

### 3. Functional choice for lattices

**Strongly bound solids (Tran, Stelzer, Blaha 2016, 44 solids, experiment corrected for zero-point).** Lattice-constant mean error (ME) / MAE in Å, and MARE:

| Functional | ME / MAE (Å) | MARE |
|---|---|---|
| PBE | +0.056 / 0.061 | 1.2% |
| PBEsol | −0.005 / 0.030 | 0.6% |
| SCAN | +0.018 / 0.030 | 0.6% |
| MGGA_MS2 | | 0.6% |
| PBE-D3(BJ) | | 0.9% |
| PBEsol-D3 (overbinds: ME −0.031) | | 0.9% |
| HSE06-like YSPBE0 | | 1.1% |
| PBEsol0 | | 0.5% |

**Larger sets.**
- Kothakonda et al. 2023 (>1000 solids, volumes vs experiment, Å³/atom; signed ME / MAE):

  | Functional | ME | MAE |
  |---|---|---|
  | PBE | +0.77 | 0.98 |
  | SCAN | −0.11 | 0.58 |
  | r2SCAN | +0.24 | 0.59 |
  | SCAN+rVV10 | −0.32 | 0.59 |
  | r2SCAN+rVV10 | −0.11 | 0.50 (best) |

- Kingsbury et al. 2022 (~6000 MP solids) found that r2SCAN gives slightly larger lattice constants than SCAN, and better formation energies than SCAN or PBEsol.
- Hao et al. 2012 (58 solids, with zero-point correction): PBEsol and revTPSS were the most accurate, at <0.7% MARE.

**Layered materials (L28, Ning et al. 2022).** Against experiment, MAD of the interlayer c = 0.139 Å for r2SCAN+rVV10 (0.167 for SCAN+rVV10), and MAD of the in-plane a = 0.018 Å. Ning et al. also report that r2SCAN-D4 gives an MAE similar to r2SCAN+rVV10 on molecular dispersion tests (0.29 vs 0.18–0.20 kcal/mol). Tran et al. 2019 found rev-vdW-DF2 the most balanced nonlocal vdW functional for weak *and* strong solids.

**Relevance to CaAl2Si2-type Zintls.** Sr²⁺ is **ionically** bonded between [Cd2Sb2]²⁻ or [Sn2As2]²⁻ slabs. These are not vdW-gap materials like graphite or MoS2. Dispersion is therefore a correction of a few tenths of a percent, mostly along c, not the dominant term.
- Expectation: PBEsol and r2SCAN bracket experiment, consistent with our finding that both reproduce the SrSn2As2 internals.
- Recommendation: use r2SCAN and r2SCAN-D4 as a pair. D4 via `dftd4` (`pip install dftd4`; v4.3.0 wheel available) through ASE `SumCalculator`; it provides stress. The D4 shift is an estimate of the dispersion uncertainty.
- **Do not add D3 to PBEsol.** PBEsol already absorbs part of the binding, and PBEsol-D3 overbinds (ME −0.031 Å).
- Our known PBE "2× off" result for internals is consistent with PBE underbinding the Sr–anion interlayer contacts.

**GPAW specifics (checked in this installation).**
- Meta-GGA (r2SCAN) stress is implemented in `gpaw/xc/mgga.py`; the existing autorelax already uses it.
- vdW-DF family via the built-in `vdw.py`: `stress_tensor_contribution` raises `NotImplementedError`. libvdwxc (which has stress) is **not compiled**. So no optB86b-vdW, optB88-vdW, vdW-DF-cx or BEEF-vdW *cell* relaxations without rebuilding GPAW with libvdwxc.
- rVV10 is not available natively in GPAW, as far as I can tell. r2SCAN+rVV10 is therefore a VASP/QE option. Our QE 7.3.1 build has rVV10, but QE r2SCAN+rVV10 needs norm-conserving or MGGA-compatible pseudopotentials.
- HSE structural relaxation is not worth it: lattices are PBE-like and cost is two orders of magnitude higher. Use r2SCAN geometries for HSE/TB09 gaps. Our HSE/TB09 gaps are structure-sensitive, so fix the protocol as "r2SCAN(+ZPAE) structure → HSE/TB09 single shot" and report the PBEsol-structure gap as a sensitivity check.

### 4. Zero-point and thermal expansion (0 K DFT vs room-temperature XRD)

- **Magnitude.** In Råsander & Moram 2015 (Debye-model ZPAE, room-temperature experiment), the static-lattice references are: Si 5.430 → 5.415 Å (−0.28%), Ge 5.658 → 5.646 (−0.21%), GaAs 5.648 → 5.637 (−0.19%), C 3.567 → 3.545 (−0.6%).
  - Hao et al. 2012 found the Debye/Dugdale-MacDonald estimate overestimates the correction by about 2× for diamond and zinc-blende solids, relative to QHA with DFPT phonons. So the true ZPAE+thermal correction for Si/Ge/GaAs is about 0.1–0.2%.
  - **This is the same size as our 0.1–0.3% target**, so it cannot be skipped.
- **Layered Zintls.** Heavy, soft (Sr/Sb/Cd) lattices have small ZPAE (low Debye temperature) but larger 0→300 K thermal expansion, especially along c. My order-of-magnitude estimate, not from a measured source, is α ≈ 1–3×10⁻⁵ K⁻¹, giving ~0.3–0.6% in c by 300 K. I found no measured a(T), c(T) for SrCd2Sb2 or SrSn2As2 in this search.
  - Either get low-temperature (≤20 K) diffraction data, or compute the correction.
- **Cheap computation: anisotropic QHA with MLIP phonons.**
  1. Build a 3×3 to 5×5 grid in (a, c), relaxing z at each point with the MLIP.
  2. Compute phonopy free energies F_vib(a, c, T) with the MLIP.
  3. Minimize E_static(a, c) + F_vib(a, c, T).
  4. Take **Δa(T) = a_QHA(T) − a_static and Δc(T) from the MLIP**, and add them to the DFT static values. This is a Δ-correction, so MLIP errors in absolute lattice constants cancel to first order.

  Alternatively, use the Grüneisen route: mode Grüneisen tensors from ±1% strained MLIP phonons plus the DFT/MLIP elastic constants give α_a, α_c directly (phonopy `gruneisen` + `qha`, phonopy 4.8.3 installed).
- **Model choice for phonons.** Use a conservative, non-softened model. MatterSim-v1 had the best MDR phonons (PBE). MACE-OMAT-0 is advertised for phonons. Among r2SCAN models, PET-MAD-1.6 and MACE-MATPES-r2SCAN-0 have no published MDR scores I could find, so validate one Γ-point or zone-boundary frequency against GPAW finite differences.
  - A 20–30% error in the Grüneisen parameters gives a 20–30% error in a 0.2–0.5% correction, i.e. ≤0.1% in a. Acceptable.

### 5. Optimizers and algorithmic advances

- **Preconditioning.** ASE `PreconLBFGS` with the `Exp` preconditioner (Packwood, Kermode, Mones 2016) gives ≥2× speedups for *hundreds* of atoms, growing with size. ASE's `precon='auto'` falls back to the identity below 100 atoms, so it is **irrelevant for 5-atom cells**. The cell degrees of freedom need a good *elastic* preconditioner instead:
  - `ase.optimize.CellAwareBFGS` (new in ASE ≥3.24; present in 3.29) builds the cell block of H0 from a bulk modulus and Poisson ratio. It requires `FrechetCellFilter(..., exp_cell_factor=1.0)`. Feed it B0 from the MLIP: a one-line change.
  - Better still: the **full MLIP Hessian as H0** (positions × cell coupling included). This is the "relax in a few steps" approach that works today.
- **FIRE 2.0** (Guénolé et al. 2020; `ase.optimize.FIRE2`) is robust but needs more gradient evaluations than BFGS near a quadratic minimum. Use it for the MLIP stage or for badly strained starts, not for the DFT polish.
- **Symmetry.** FixSymmetry (already used) reduces the problem to 4 parameters. One could also optimize directly in the symmetry-adapted (a, c, z1, z2) space: BFGS on 4 variables with forces and stress projected. This is equivalent but numerically cleaner. With an MLIP Hessian, 2–4 Newton steps suffice.
- **Pulay stress.** GPAW PW keeps the G-vector set fixed when the cell changes, so the effective cutoff drifts. Options: (i) the existing re-basis loop; (ii) stress convergence at a higher ecut than forces (already in the ladder); (iii) start the DFT polish from an MLIP-converged cell, so the cell barely moves and usually only **one** re-basis cycle is needed. This is part of the 3–5× saving.
- **Fewer SCF restarts.** Keep one GPAW calculator alive within a cycle; GPAW reuses the previous density and wavefunctions as the next guess. Rebuild it only at re-basis. Use a tight SCF only in the last steps: e.g. `convergence={'forces': 1e-4}` adapted to fmax. ASE `GPMin` (Gaussian-process minimizer, del Río et al. 2019) reduces evaluations for small molecules but scales poorly with cell DOF. With an MLIP Hessian it brings nothing extra.
- **"One-step relaxation" generative models.** DeepRelax (Yang et al., Nat. Commun. 2024) and E3Relax (2025) predict relaxed structures directly in milliseconds. They are trained on PBE MP-like data, so their accuracy is below a uMLIP relaxation for our purpose. Useful only for screening thousands of candidates.

### 6. Structural uncertainty and propagation to band gaps

Treat structural error as a covariance Σ over p = (a, c, z1, z2). Collect it from:
1. **Functional spread.** PBEsol, r2SCAN, r2SCAN-D4 (and PBE as an outer bound), all at converged numerics.
2. **MLIP committee.** PET-MAD shallow ensemble (built into `upet`, last-layer ensembles) plus MACE-MATPES-r2SCAN and 7net-omni r2SCAN. Use only as a check of the MLIP stage, not as DFT uncertainty.
3. **Experiment-calibrated ensemble.** PET-UAFD / PET-EXP (Kellner et al. 2026, `upet`) gives uncertainty *relative to experiment*, calibrated on lattice constants and bulk moduli of the Tran set. This is the closest thing to an error bar we can quote against XRD.
4. **BEEF-family ensemble.** GPAW `BEEFEnsemble` supports BEEF-vdW, mBEEF and mBEEF-vdW energies, giving 2000 non-self-consistent ensemble energies (Wellendorff et al. 2012, 2014). With no vdW stress, run it as an E(a, c) map: ~9–16 single points at MLIP/DFT-relaxed z, then fit and minimize per ensemble member. The resulting σa, σc is a Bayesian functional uncertainty. Typically it is of order the functional spread (~0.5–1%), so it is coarse but principled.
5. **Numerical error.** From the convergence ladder: ΔF and Δσ between the last two rungs, mapped to Δp through the Hessian.

**Propagation.** Compute g = ∂Eg/∂p by central finite differences: 4 × 2 band-structure single points. These can be PBE or TB09; derivatives are less functional-sensitive than absolute gaps. Then σ_Eg² = gᵀ Σ g. The same applies to the loss function at the relevant ω.

Reference magnitudes:
- SrCd2Sb2: ∂Eg/∂z(Sb) ≈ 1.7 eV/Å.
- GaAs: gap volume deformation potential ≈ −8 eV (literature value, not re-checked here), so 0.1% in a (0.3% in V) gives ≈ 25 meV. Lattice errors of 0.1–0.3% therefore mean 25–75 meV on direct gaps. This supports ZPAE corrections and an honest Σ.

---

## (c) Proposed workflow for `src/dftkit/autorelax.py`

**Stage −1 (existing): symmetry + convergence ladder.** Unchanged, but run the convergence single points at the MLIP-relaxed structure rather than the input structure.

**Stage 0: MLIP pre-relax (new, `mlip_prerelax(atoms, models)`).**

```python
# pip install upet mace-torch sevenn   (CPU wheels of torch are enough)
import numpy as np
from ase.constraints import FixSymmetry
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS, FIRE2

def mlip_calc(name):
    if name == 'pet-mad-r2scan':
        from upet.ase import UPETCalculator
        return UPETCalculator(model='pet-mad-s', version='1.6.0', device='cpu')
    if name == 'mace-r2scan':
        from mace.calculators import mace_mp
        return mace_mp(model='mace-matpes-r2scan-0', device='cpu', default_dtype='float64')
    if name == '7net-r2scan':
        from sevenn.calculator import SevenNetCalculator
        return SevenNetCalculator('7net-omni', modal='matpes_r2scan', device='cpu')

def mlip_relax(atoms, calc, fmax=1e-3):
    a = atoms.copy(); a.calc = calc; a.set_constraint(FixSymmetry(a))
    flt = FrechetCellFilter(a, exp_cell_factor=1.0)   # same filter as the DFT stage
    FIRE2(flt, logfile=None).run(fmax=0.02, steps=500)
    BFGS(flt, logfile=None).run(fmax=fmax, steps=500)
    return a

def generalized_hessian(atoms, calc, h=2e-3):
    """Finite-difference Hessian in FrechetCellFilter coordinates (3(N+3) DOF)."""
    a = atoms.copy(); a.calc = calc
    flt = FrechetCellFilter(a, exp_cell_factor=1.0)
    x0 = flt.get_positions().ravel().copy(); n = x0.size; H = np.zeros((n, n))
    for i in range(n):
        for s in (1, -1):
            x = x0.copy(); x[i] += s * h
            flt.set_positions(x.reshape(-1, 3))
            H[i] -= s * flt.get_forces().ravel() / (2 * h)
    H = 0.5 * (H + H.T)
    w, v = np.linalg.eigh(H)
    return (v * np.clip(w, 0.5, None)) @ v.T   # floor removes rotations/soft modes (eV/A^2)
```

Record the committee spread of (a, c, z) across the three models. If it exceeds about 1% or 0.02 Å, flag the result and fall back to the old path.

**Stage 1: DFT polish (modify `relax_one`).** Start from the PET-MAD (r2SCAN) minimum, or MACE when doing PBEsol. Replace `BFGS` with a Hessian-seeded BFGS:

```python
class SeededBFGS(BFGS):
    def __init__(self, *args, H0=None, **kw):
        self._H0 = H0; super().__init__(*args, **kw)
    def initialize(self):
        super().initialize()
        if self._H0 is not None and self._H0.shape == self.H0.shape:
            self.H0 = self._H0.copy()
# usage: flt = FrechetCellFilter(a, exp_cell_factor=1.0); SeededBFGS(flt, H0=H_mlip, maxstep=0.05).run(fmax=c['fmax'])
```

Changes:
- Do a single combined positions+cell stage instead of z-then-cell, since the start is already close.
- Keep FixSymmetry and the Pulay re-basis loop; it should now stop after one cycle.
- Optional dispersion variant: `from dftd4.ase import DFTD4; from ase.calculators.mixing import SumCalculator; calc = SumCalculator([gpaw_calc, DFTD4(method='r2scan')])`.
- Functionals: `['pbesol', 'r2scan', 'r2scan+d4']`.
- Log the number of DFT gradient calls for a before/after comparison. Acceptance test: Si, then SrCd2Sb2, against the current autorelax.json.

**Stage 2: ZPAE/thermal correction (new, `thermal_correction(atoms, calc, T=(0, 300))`).**
1. Grid a, c over ±1.5% (5×5), relaxing z at each point with the MLIP.
2. Run phonopy at each grid point (supercell ~3×3×2, 90 atoms; minutes per point on CPU with MACE/PET).
3. Fit F(a, c, T) = E_MLIP(a, c) + F_vib(a, c, T) with a 2D quadratic or cubic and minimize.
4. Report δa(T) = a(T) − a_static (MLIP). Use the same for c and z.
5. Final reported values: p_DFT,static + δp(T), compared with experiment at the measurement temperature.
6. Cross-check one grid point's phonons (Γ optical modes) against GPAW finite differences.

**Stage 3: uncertainty (new, `structure_uncertainty`).** Assemble Σ from the functional spread, ZPAE-model spread (two MLIPs), numerical ladder error, and optionally PET-UAFD or a mBEEF E(a, c) map. Compute the gap gradients g with 8 band single points and write σ_Eg into autorelax.json, next to the chosen structure. Downstream loss-function runs read it.

**Expected outcome.**
- Per material and functional: from ~15–30 to ~4–8 DFT gradient evaluations (3–5× faster).
- Numerical structure converged to ≤0.005 Å.
- Against experiment, after ZPAE/thermal: ~0.3–0.6% typical. That is limited by the functional, and now carries a quoted error bar rather than an unknown offset.
- Getting reliably below ~0.3% against experiment would need beyond-semilocal theory or calibration on structurally similar compounds (e.g. CaZn2Sb2, SrZn2Sb2, EuCd2Sb2 measured structures). The PET-UAFD approach is a cheap way to do that calibration.

---

## (d) References

- Loew, Sun, Wang, Botti, Marques, *Universal MLIPs are ready for phonons*, arXiv:2412.16551 (2024). https://arxiv.org/abs/2412.16551
- Loew, Schmidt, Botti et al., *Universal MLIPs under pressure*, arXiv:2508.17792 (2025). https://arxiv.org/abs/2508.17792
- Riebesell et al., *Matbench Discovery*, Nat. Mach. Intell. (2025); leaderboard/YAML data at https://github.com/janosh/matbench-discovery (snapshot 19 Oct 2026). https://matbench-discovery.materialsproject.org
- Deng et al., *Overcoming systematic softening in uMLIPs by fine-tuning*, arXiv:2405.07105 (2024). https://arxiv.org/abs/2405.07105
- Kaplan et al., *MatPES: a foundational PES dataset for materials* (PBE + r2SCAN), arXiv:2503.04070 (2025). https://arxiv.org/abs/2503.04070
- Kuner, Kaplan, Persson, Asta, Chrzan, *MP-ALOE: an r2SCAN dataset for uMLIPs*, npj Comput. Mater. (2025); arXiv:2507.05559. https://arxiv.org/abs/2507.05559
- Malosso, Bigi, ..., Ceriotti, Mazitov, *MAD-1.6 / PET-MAD-1.6 (r2SCAN)*, arXiv:2603.02089 (2026). https://arxiv.org/abs/2603.02089 ; code https://github.com/lab-cosmo/upet
- Kellner, Hansen, Bligaard, Jacobsen, Ceriotti, *Errors that matter: uncertainty-aware uMLIPs calibrated on experiments (PET-UAFD)*, arXiv:2604.24607 (2026). https://arxiv.org/abs/2604.24607
- Kim, You, Park et al., *SevenNet-Omni: cross-domain transfer for uMLIPs*, arXiv:2510.11241 (2025). https://arxiv.org/abs/2510.11241 ; docs https://sevennet.readthedocs.io
- MACE foundation models list: https://github.com/ACEsuit/mace-foundations ; Batatia et al., *MACE-MP-0*, arXiv:2401.00096.
- Tompa, Varga-Umbrich, Batatia, *Fine-tuning MLIP foundation models: strategies*, arXiv:2606.12704 (2026). https://arxiv.org/abs/2606.12704
- Wood et al., *UMA: universal models for atoms*, arXiv:2506.23971 (2025). https://arxiv.org/abs/2506.23971
- Rhodes et al., *Orb-v3*, arXiv:2504.06231 (2025). https://arxiv.org/abs/2504.06231
- Yang et al., *MatterSim*, arXiv:2405.04967 (2024). https://arxiv.org/abs/2405.04967
- Mannan et al., *UniFFBench: uMLFFs vs experiment*, arXiv:2508.05762 (2025). https://arxiv.org/abs/2508.05762
- Tahmasbi et al., *Benchmarking uMLIPs on elemental systems*, arXiv:2512.20230 (2025). https://arxiv.org/abs/2512.20230
- Matlantis PFP v8 (r2SCAN), arXiv:2603.11063 (2026). https://arxiv.org/abs/2603.11063
- Chen & Ong, *M3GNet* (pre-relaxation CPU saving 2.97×), Nat. Comput. Sci. 2, 718 (2022); arXiv:2202.02450.
- Tran, Stelzer, Blaha, *Rungs 1 to 4 of DFT Jacob's ladder: lattice constant, bulk modulus, cohesive energy*, J. Chem. Phys. 144, 204120 (2016); arXiv:1603.01504. https://arxiv.org/abs/1603.01504
- Tran, Kalantari, Traoré, Rocquefelte, Blaha, *Nonlocal vdW functionals for solids: choosing an appropriate one*, Phys. Rev. Mater. 3, 063602 (2019); arXiv:1903.00284.
- Kingsbury et al., *Performance comparison of r2SCAN and SCAN for solids*, Phys. Rev. Mater. 6, 013801 (2022). https://link.aps.org/doi/10.1103/PhysRevMaterials.6.013801
- Kothakonda et al., *Testing r2SCAN for thermodynamic stability of solids with and without vdW correction*, ACS Mater. Au (2023); arXiv:2208.02841.
- Ning, Kothakonda, Furness, Kaplan, ..., Sun, *r2SCAN+rVV10*, Phys. Rev. B (2022); arXiv:2204.11717.
- Ehlert, Huniar, Ning, Furness, Sun, Kaplan, Perdew, Brandenburg, *r2SCAN-D4*, J. Chem. Phys. 154, 061101 (2021).
- Hao, Fang, Sun, Csonka, Philipsen, Perdew, *Lattice constants from semilocal functionals with zero-point phonon correction*, Phys. Rev. B 85, 014111 (2012). https://link.aps.org/doi/10.1103/PhysRevB.85.014111
- Råsander & Moram, *Accuracy of DFAs for elastic constants of insulators and semiconductors* (ZPAE-corrected lattice constants), J. Chem. Phys. 143, 144104 (2015); arXiv:1505.02379.
- Packwood, Kermode, Mones et al., *A universal preconditioner for condensed-phase materials*, J. Chem. Phys. 144, 164109 (2016); arXiv:1604.02570.
- Guénolé et al., *Assessment and optimization of FIRE (FIRE 2.0)*, Comput. Mater. Sci. 175, 109584 (2020).
- del Río, Mortensen, Jacobsen, *Local Bayesian optimizer for atomic structures (GPMin)*, Phys. Rev. B 100, 104103 (2019).
- Yang et al., *DeepRelax: iteration-free crystal structure relaxation*, Nat. Commun. 15 (2024); arXiv:2404.00865.
- Wellendorff et al., *BEEF-vdW with Bayesian error estimation*, Phys. Rev. B 85, 235149 (2012); *mBEEF*, J. Chem. Phys. 140, 144107 (2014).

*Caveats on recency.* The MLIP field moves monthly. Leaderboard positions above are from the 19 Oct 2026 repository snapshot. I found no published lattice-constant-vs-experiment benchmark for PET-MAD-1.6, MACE-MATPES-r2SCAN or SevenNet-Omni(r2SCAN) beyond the PET-UAFD table, so the Stage 0 accuracy should be measured on Si/Ge/GaAs first (one afternoon).
