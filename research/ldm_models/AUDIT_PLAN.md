# Plan: phonon-aware Migdal + full physics and code audit (`research/ldm_models`)

Written 2026-12-06, to run after the next usage resets. Work in order; each step ends with tests green, commit, PR merged,
HANDOFF entry. Nothing outside `research/` is edited; CCDarkSens is only called.

## 0. Phonon-aware Migdal (Berghaus, Essig, Hochberg, Shoji, Sholapurkar, arXiv:2210.06490) — first, ~3–4 h

Why: our Migdal uses the impulse approximation (free nucleus, E_N ≥ 4 ω̄_ph) and stops at ~20 MeV. DAMIC-M 2025 uses this
formalism down to 1 MeV.

Design (new module `ldm/migdal_phonon.py`, keep `higgs_portal.migdal_*` as the impulse-approximation reference):
1. Nuclear side: incoherent harmonic approximation. The nuclear dynamic structure factor is
   S(q,E) = e^{-2W(q)} Σ_n (q²/2m_N)^n / n! · T_n(E), with T_1 = D(E)/E (D = phonon DOS, normalised), T_n = T_1 ⊗ T_{n-1},
   and 2W(q) = (q²/2m_N) ∫ dE D(E)/E. For large q it must tend to the impulse approximation: a Gaussian around q²/2m_N with
   width² = (q²/2m_N)·⟨E⟩ (check numerically).
2. Electronic side: keep the loss-function factor and Z_ion(k) from `higgs_portal.migdal_I`. In the phonon formalism the
   E_N factor in dP/dω = E_N I(ω) becomes q²/2m_N inside the q-integral (2210.06490 eqs. for the "soft limit").
   Confirm the exact replacement and the velocity-integral ordering from the paper before coding.
3. Si phonon DOS: from DarkELF's Si data (published table), or from our own DFPT run (queue 27 Si e-ph workflow); compare
   both.
4. Validation:
   - for m_χ ≥ 50 MeV, must reproduce the impulse-approximation result within ~10%;
   - reproduce Fig. 2 or 3 of 2210.06490 (Si, heavy mediator) within a factor of ~1.5;
   - compare with the DAMIC-M 2025 Migdal curve, aiming for the same factor of ~2 found above 25 MeV.
5. Run `hp_migdal_phonon` through CCDarkSens (31 masses), add it to Fig. `hp_limits`, and update the report (Sec. 4 and the
   results section).

## 1. Physics audit — every formula against its source

For each item: re-derive, then check the code line, the source equation number, and the numerical cross-check. Log
pass/fail in a table appended to this file.

| # | item | check |
|---|---|---|
| P1 | master rate (core.dRdomega) | units/prefactor; reproduce QEDark-style Si heavy/light curve (Essig et al. 1509.01598) at 3 masses |
| P2 | inelastic kinematics | v_min formula, q-window roots incl. exothermic branch; endothermic mass threshold vs analytic √(2δ/v_max²) |
| P3 | excited fraction f | report treats limits as fσ̄e: confirm f ≈ 1/2 statement and the Tucker-Smith/Weiner and Baryakhtar et al. references |
| P4 | Higgs-portal couplings | f_N = 0.30 vs 0.308; 1/π vs 1/4π (Dirac vs real scalar); σ̄e/σn ratio plot |
| P5 | Migdal (impulse) | I(ω) prefactor 4α/(3π²ω⁴m_N); compare with DarkELF `dRdomega_migdal` for Si at 3 masses (install darkelf in scratch) |
| P6 | Z_ion(k) | Slater core form factor vs DarkELF tabulated ionic form factor |
| P7 | nuclear recoils | Lindhard k = 0.146 and the conversion to electron-equivalent energy; Si quenching data (Chavarria 2016, Sarkis 2020+) |
| P8 | SIMP/ELDER band | re-digitise the ELDER Fig. 3 line; y_WIMP formula and ξ factor against 1706.05381 |
| P9 | overburden | electronic and nuclear stopping; Thomas–Fermi screening; compare with DAMIC-M 2025 ceiling and DaMaSCUS-CRUST |
| P10 | absorption | Mitridate et al. eq. numbers; ALP factor 3m²/4m_e²; 130 K optical data provenance |
| P11 | fermionic absorption | re-derive the 1/4 spin average and S(q,ω) normalisation; free-electron limit test; compare with Dror et al. Xe curve shape |
| P12 | EDM form factor | (αm_e/q)² convention vs the literature definition of σ̄e for dipoles (Catena et al.) |
| P13 | halo and exposure | SHM parameters same as CCDarkSens; ρ = 0.3 GeV/cm³ consistently; year definition |
| P14 | ionization | cascade_mc vs step model; why some chain limits beat the background-free ideal (check pattern_lowdc counting) |
| P15 | report claims | every number in the text and Table 2 regenerated from results/limits.json by script (no hand-typed numbers) |

## 2. Code audit

| # | item | action |
|---|---|---|
| C1 | paths | grep for hard-coded /home or ~/work outside `dmt_expand`; `PREV`, `SI_RESPONSE` via env |
| C2 | numerics | q and v grid convergence (nq, nv doubled → change < 2%); Si ELF fine structure at small q and the large-q join step |
| C3 | grid edges | rates truncated at Emax = 50 eV and at omega_max of the table; flag configs where the spectrum is cut off |
| C4 | CCDarkSens contract | file naming, units (events/kg/yr/eV), the gap_eV floor, coupling scaling (σ vs g²) per config |
| C5 | limits.json | concurrent-write safety; record metadata (git hash, date, analysis, variant) per key |
| C6 | tests | add tests: inelastic δ→0 equals elastic; Migdal impulse vs phonon at high mass; absorption vector = dark-photon formula; EDM q-weight; table-builder for the report |
| C7 | reproducibility | `make`-style script: run all configs → plots → tables → PDF from a clean checkout |
| C8 | style | docstrings with source eq. numbers, remove dead code, `ruff` clean |

## 3. Deliverables
- Updated `latex/ldm_report.tex`: an audit appendix (pass/fail table, fixes made).
- Table 2 auto-generated (`scripts/make_tables.py`).
- HANDOFF.md entry; PR merged.
