# Rate-generation code: physics, effectiveness and efficiency audit (2026-12-14)

Scope: every rate path used by `scripts/run_limits.py`:
- `ldm/core.py`, `eft.py`, `inelastic.py`, `charge_radius.py`, `higgs_portal.py`, `migdal_phonon.py`, `absorption.py`, `fermionic_absorption.py`, `luminous.py`, `idm_boltzmann.py`;
- `gaps/scalar_abs/scalar_abs.py`;
- the hand-off to CCDarkSens (`ldm/ccdarksens.py`).

Checks were done by reading the code against the literature formulas and re-deriving the key steps. Numerical tests are in `audit/rate_code_audit_timing.py`, whose results are recorded below.

## Verdict

- **No physics bugs found.** Every formula checked matches the literature or an independent derivation.
- All rate paths are numerically converged to < 0.1 %.
- The existing tests pass (19/19).
- The real weaknesses:
  - (i) approximations that are already documented but dominate the uncertainty of some models (velocity/current terms, the large-q tail, the nuclear-recoil yield);
  - (ii) untested modules;
  - (iii) an I/O-heavy hand-off to CCDarkSens, which is where the time and disk go. Rate generation itself is not the bottleneck.

## 1. Physics checks

| item | check | result |
|---|---|---|
| master rate, `core.dRdomega` | kinematics v_min = \|(ω+δ)/q + q/2m\|; both branches of the q-window for ω+δ ≤ 0 re-derived | correct; tests vs two independent implementations (dmtargets, millicharge) pass |
| screening | density couplings (vector *and* scalar mediator) use the full interacting density response ∝ Im[−1/ε]; electron-spin terms use Im ε | correct: an unpolarised crystal has no linear charge response to a spin perturbation |
| spin averages, `eft.AB` | re-derived 3/16 c4², c4c6, c6², c9², c10², c11², B terms for spin ½ | correct; numerically A, B = analytic \|M\|² to 1e-12 for the magnetic dipole and anapole |
| model coefficients | magnetic dipole c1, c4, c5, c6; anapole c8, c9 (Catena et al. 1912.08204, Table 1) | correct |
| EDM two ways | `eft` (c11) vs `core` with (q0/q)² weight | agree to 1e-6 |
| charge radius | q² cancels the photon propagator; q^μ q̸ term vanishes on the conserved current → σ̄e = μ²e²b²/π, F = 1, screened | correct; rate = heavy mediator at σ̄e(b) exactly |
| inelastic | same \|M\|² as elastic dark photon; δ only in kinematics; f multiplies ρ | correct; δ → 0 continuous |
| magnetic inelastic (new δ in `eft`) | δ = 0 bit-identical to elastic; δ = 1e-3 eV continuous; endo suppressed, exo enhanced | correct to O(δ/m); the v⊥ definition keeps the elastic form (subleading) |
| vector absorption | R = κ²(ρ/ρ_T) Im[−1/ε(m)] = (ρ/ρ_T m) κ_eff² σ1 with κ_eff = κ/\|ε\| | correct |
| ALP absorption | R = (g_aee/e)²(ρ/ρ_T)(3m²/4m_e²) Im ε | correct (axio-electric) |
| scalar absorption | EXCEED-DM velocity response (2106.12586 Eqs. 55-56), ρ rescaled 0.4 → 0.3, m ≥ 3.5 eV | correct; their pseudoscalar output reproduces ours to 0.7-1.4 |
| fermionic absorption | q = m − ω line; free-electron limit Γ = n_e σ_e/(1+q/m_e) | correct (tested) |
| nuclear recoil | dR/dE_R = ρσ_nA²F²η/(2mμ_n²); Helm F² ≥ 0.997 up to 1 GeV; Jacobian dE_ee/dE_R on a non-uniform grid | correct |
| Migdal, soft limit | dP/dω = E_N I(ω), ⟨\|v·k̂\|²⟩ = v²/3; q± kinematics; ∫d³v f v J with η' = −F/v | correct |
| Migdal, lattice | Poisson phonon sum, exact recursion to p = 10, Gaussian above; free-ion limit and Berghaus Fig. 3 tested | correct (0.91-1.16 vs Ref.; 1.12-1.28 vs DAMIC-M published) |
| luminous | coherent screened-atom scattering; charge-dipole dσ/dq = 2αμ²Z²/q (leading term); Γ = μ²δ³/π | correct |
| Higgs portal couplings | σ_e/σ_n ratio; f_N = 0.30 in code vs 0.308(18) in the document | cosmetic: σ_n limits do not depend on f_N, only the coupling conversion does (5 %) |
| CCDarkSens hand-off | 0.01 eV bins sampled at centres; absorption triangles 0.1 eV wide (10 bins) | ≤ 1 % integration error |

## 2. Approximations that set the uncertainty (documented; rank by impact)

1. **Velocity/current terms of the magnetic dipole and anapole.** The electron-current responses are not computed on QCDark2. They are transferred from QEdark-EFT as a factor K of 1.45-1.6 (anapole) and 2.2-3.0 (magnetic dipole) in the 1 e- bin, with a lo/hi bracket. This is the largest physics systematic of the spin family: quote the bracket.
2. **Large-q tail (q > 25 αm_e).** The IA continuation raises the anapole rate by 1.33 (100 MeV) and 1.53 (1 GeV); the slope variant gives 1.43/1.81. The magnetic dipole changes by < 2 %. The `core` path (heavy/light/iDM/EDM/charge radius) has **no** tail. Measured for a contact interaction, the tail adds 1.5-2.2 % to the total at 0.1-1 GeV, ≤ 1 % in the 2-4 e- bins and 0.2 % at 1 e-. Negligible and conservative.
3. **Nuclear-recoil yield** (Higgs portal near a GeV): IMPACT vs Lindhard.
4. **50 eV ceiling of every spectrum** (QCDark2 ω range). It is irrelevant for the ≤ 4 e- pattern analysis, but it truncates the n_e 1-20 window at about 13 e- and fermionic absorption above about 7 keV. Conservative.
5. **Migdal + recoil energies are not summed** (the electronic energy only). Conservative.
6. **Boltzmann excited fraction:** not yet compared with Garcia et al. 2025 (PUBLICATION_GAPS item 3).
7. Lattice temperature: the headline Migdal uses T = 0; at 130 K the total differs by < 1e-4. Not an issue.

## 3. Numerical convergence (per mass, QCDark2)

| path | refinement | change in total rate |
|---|---|---|
| heavy 100 MeV | dE 0.01 → 0.05; nq 600 → 300/1200 | < 1e-4 |
| light 10 MeV | nq 600 → 1200 | < 1e-5 |
| iDM exo 10 eV, 1 MeV and 100 MeV | nq 800 → 2400/3200 | < 1e-5 |
| Migdal (lattice), 300 MeV | nq 160 → 320, nk 640 → 1280 | 3e-4 |

## 4. Efficiency

**Rate generation per mass:**

| path | time |
|---|---|
| heavy / light / iDM / charge radius / EDM | 0.2-1.5 s |
| magnetic dipole / anapole | 3.6 s |
| lattice Migdal | 6-9 s |
| impulse Migdal | 9 s |
| nuclear recoil, absorption | ms |

A full 31-mass configuration costs 10 s to 5 min. That is not the bottleneck.

**Hand-off to CCDarkSens (the real cost):**
- `write_rate_grid` writes one CSV per (mass, coupling): 31 × 133 = **4123 files per configuration**, ~5000 lines each. They are identical up to a scale factor, and are rewritten on every run.
- Today: 4.7 GB in about 150k files under `$DMT_WORK/ldm` (126 MB for elastic_heavy, 153 MB for idm_exo10).
- Every scan then reads all of them.
- This is the pattern behind the Nov 30 I/O freeze, at 1/10 the scale.

Remedies that leave CCDarkSens untouched:
1. **Adaptive coupling window.** Estimate the UL per mass from the spectrum (ideal counting), then write about 6 per decade over ±3 decades around it (about 37 files instead of 133). Fall back to the full grid if the UL lands at an edge. This gives 3.6× fewer files and less read time.
2. **Cache.** Skip rewriting when a hash of (spectrum, grid) is unchanged. Re-runs with new analyses (as in the exposure scans) then write nothing.
3. **Prune grids** of finished configurations after their limits are stored (the ROOT files keep the profile scans).

**Smaller points:**
- `absorption.load_optical` reads the file on every call.
- `_scalar_rate` re-inserts into `sys.path` on every call.
- The impulse Migdal has a closed-form E_N integral (F = 1 and light mediator) that would make it about 100× faster.
- `eft.dRdomega` and `core.dRdomega` loop over ω in Python (vectorisable, 3-5×).

None of these matters at current scale.

**Implemented (Dec 14-15, commits 0b2c5b32, 069fdaf5).** Remedies 1 and 2 are in `ldm/ccdarksens.py` (`window_plan`, `scan_windowed`, manifest-hash cache in `write_rate_grid`, `prune_rate_grid`) and are the default in `run_limits.py` (`full_grid`/`LDM_FULL_GRID=1` keeps the old path). The window comes from a hard bound rather than an estimate: no limit can lie below S_MIN/(R_tot·EXPO_MAX) (0.82 events at 100 kg-yr). It spans 7 decades above that bound. Masses are grouped into separate scans, and edge masses are rescanned to the top of the grid.

Validation (`audit/window_validation.py`, queue job winval2, Dec 15; compared with the stored full-grid results, pattern_lowdc @ p100K):

| config | files (window / full) | masses compared | Asimov ratio | classical ratio |
|---|---|---|---|---|
| elastic_heavy | 926 / 4123 | 17 | 1.0000-1.0001 | 0.996-1.010 |
| idm_exo10 | 1685 / 4123 | 31 | 1.0000-1.0001 | 0.996-1.012 |
| anapole | 916 / 4123 | 17 | 1.0000 | 0.994-1.012 |
| vec_abs | 837 / 1744 | 13 | 1.0000-1.0002 | 0.999-1.010 |
| fabs | 663 / 1417 | 9 | 1.0000 | 1.002-1.008 |

- No mass has a limit in only one of the two.
- The few absorption masses listed as unmatched in the json are the same masses: their log10 keys differ only in the 4th decimal.
- The Asimov limits are identical, since the couplings are points of the same grid.
- The classical recalibration moves by at most ±1.2%, because its q(σ) fit sees a narrower coupling range. This is well inside the classical-vs-Asimov differences we quote.
- Scans take 7-14 s per configuration, and re-runs write nothing.
- Old full grids are not yet pruned (`prune_rate_grid`, pending the user's OK).

## 5. Effectiveness: structure and tests

- **Structure.** One master formula (`core`) plus one operator layer (`eft`) cover all electron-scattering models. Absorption, Migdal and nuclear recoil each have one module. Configurations are declarative (`CONFIGS`). Two paths exist by design: impulse vs lattice Migdal, and `core` vs `eft` for the EDM (cross-checked).
- **Tests.** 19 tests, all passing, cover core, inelastic, Higgs portal, Migdal, absorption, quenching data and statistics. **Untested:**
  - `eft` (spin algebra, EDM equivalence, δ ≠ 0 limit);
  - `charge_radius`;
  - `idm_boltzmann` (detailed-balance limit, f → ½ at large m);
  - `luminous` (Γ, plateau);
  - the CCD-yield interpolation (continuity at the table ends).

  All of these were checked by hand in this audit, but none is protected against regressions.

## Recommendations (in order)

1. ~~Add regression tests for the five untested modules.~~ Done (0b2c5b32, 9 tests; 28 pass).
2. ~~Adaptive coupling window plus caching.~~ Done and validated (Sec. 4). Pruning old grids is still to do.
3. Quote the K bracket (current terms) and the tail bracket for the magnetic dipole and anapole in the systematics table (PUBLICATION_GAPS item 5).
4. Compare the Boltzmann f with Garcia et al. 2025.
5. No action on the `core` large-q tail: measured at ≤ 1 % in the analysed bins.

## 7. Mass sampling and the sub-threshold artifact (2026-12-15)

- **Adaptive mass grid** (`ldm/massgrid.py`). It is the default in `run_limits.py` (`fixed_masses` / `LDM_FIXED_MASSES=1` keeps the old grid) and in the data recasts (`damicm2025_models.py`, `idm_damicm2025.py`, `sensei_models.py`, `eft_models.py`).
  - Each interval is bisected until the midpoint matches the log-log chord to 3%, and thresholds are resolved to 5%.
  - For the projections, the test uses ideal-count proxies (≥1 e-, ≥2 e-, 2-4 e-).
  - Result: 50-160 masses per curve, instead of 13-31.
  - Largest remaining chord deviation in the plotted range: 15% for scattering curves (at charge-bin onsets), up to 60% for absorption lines where the line leaves the charge window. Both are physical (`papers/plan_numbers.json`, key `kinks`).
- **Artifact found and removed.** Below the kinematic threshold of the 2-4 e- window, CCDarkSens returns grid-quantised values that do not depend on exposure. This is single-electron saturation, not a limit.
  - The coarse grid showed it as one or two points: the "580x kink" at 0.63 MeV.
  - `run_limits.mask_noncounting` drops points, walking up from the lowest mass, whose quoted limit implies fewer than 0.3 or more than 30 signal events in the window. Genuine limits imply 0.8-1.0.
  - It is applied in every new run. `audit/mask_noncounting.py` applied it to the stored results.
  - The boundary sits at 0.84-0.94 MeV for elastic and Migdal models, which is where the limits start to depend on exposure. Nothing changes above about 1 MeV.
- **Rate files are scratch.** `ccdarksens.clear_rate_grid` runs after each configuration (`LDM_KEEP_RATES=1` keeps them). The old full grids were deleted: `$DMT_WORK/ldm` went from 4.8 GB / ~150k files to 143 MB / ~3k files (ROOT scans and logs).
