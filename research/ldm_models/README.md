# `research/ldm_models`: light-DM models beyond the standard benchmarks (Higgs portal, inelastic DM, SIMP/ELDER, ...)

Research folder, separate from the main package (`src/dmtargets`) and from CCDarkSens. CCDarkSens is only **called**: its
compiled scan reads rate tables written here, and no CCDarkSens source or config is modified.

**Report** (first version): `latex/ldm_report.pdf`, covering the physics, the math of each interaction, the implementation, the limits and the references.
**Literature notes:** `docs/lit/` holds four files with equations copied from the papers, equation numbers and arXiv IDs:

| file | topic |
|---|---|
| `higgs_portal.md` | Higgs-mixed scalar mediator, couplings, Migdal in semiconductors, constraints |
| `inelastic_dm.md` | pseudo-Dirac iDM, excited fraction, exo-/endothermic kinematics, limits |
| `simp_elder.md` | SIMP 3→2, SIMP spectroscopy, ELDER, target bands, overburden |
| `other_models.md` | fermionic absorption, dipoles, boosted DM, solar dark photons, ...: a ranked list for DAMIC-M |

## Physics in one paragraph

Every scattering model uses one formula built on the silicon energy-loss function W(q,ω) = Im[−1/ε(q,ω)]:

    dR/dω = f ρχ σ̄e / (mχ ρT μ² 8π²α) ∫ dq q³ |F_med(q)|² W(q,ω) η(v_min),    v_min = |(ω+δ)/q + q/2mχ|

The model enters only through three things:
- the mediator form factor F_med;
- the mass splitting δ (inelastic kinematics);
- the fraction f of the halo in the incoming state.

The Migdal effect, fermionic absorption and the overburden stopping power use the same W. Vector and ALP absorption use the
measured Si optical constants at 130 K (`data/Si_eps_optical_130K_v2.dat`).

**Validation** (report App. B, `audit/VALIDATION.md`): DAMIC-M 2025 and SENSEI limits rebuilt from their published counts
(Migdal 1.13–1.27, hidden photon 0.82–1.33), the QCDark2 all-electron loss function (DM-e rates 4–18 %; since 2026-12-06 the
default Si response for every model), IMPACT/Chavarria/Izraelevitch quenching data (IMPACT is the default), four measured optical
datasets (which replace the CCDarkSens table), the DAMIC-M verne overburden ceiling, BEES Fig. 3, Kuflik Fig. 3, η vs MC, textbook
statistics. Classical CLs+b limits are stored next to every CCDarkSens (asymptotic) limit (×2.7).

## Layout

| path | content |
|---|---|
| `ldm/core.py` | generic rate (massive mediator, inelastic kinematics, excited fraction), q window, simple n_e model; responses `default` = `qcdark2` (all-electron RPA), options `package` (GPAW + step IA tail) and `package_onset` (GPAW + IA tail with the calibrated final-state onset, Δ = 5.65 eV, n = 2.5) |
| `ldm/higgs_portal.py` | Higgs-portal couplings, σ̄e/σn, nuclear recoils (Lindhard or measured quenching: IMPACT 2023 default, Chavarria), Migdal from W with Z_ion(k) (impulse approximation) |
| `ldm/migdal_phonon.py` | phonon-aware Migdal (Berghaus et al. 2210.06490): lattice structure factor S(q,E) from the Si phonon DOS, exact angular form, any T |
| `ldm/inelastic.py` | pseudo-Dirac iDM (dark photon): endo/exothermic spectra, thresholds |
| `ldm/simp.py` | SIMP band: ELDER line (1706.05381 Fig. 3), complex-scalar freeze-out line, SIMP ε window |
| `ldm/overburden.py` | large-σ ceiling under Modane (electronic + screened nuclear stopping; threshold-aware `sigma_ceiling_threshold`) |
| `ldm/absorption.py` | B−L / L_e vector and ALP absorption (Mitridate et al. 2106.12586) |
| `ldm/fermionic_absorption.py` | χ e → ν e from the loss function (Dror et al. 2011.01940 normalisation) |
| `ldm/ccdarksens.py` | rate grids in the CCDarkSens contract + C++ profile-likelihood scan (pass-through model type); `classical_limits` (CLs+b from the scan's q table) |
| `scripts/run_limits.py` | configurations → grids → scans → `results/limits.json` (locked writes, provenance per key) |
| `scripts/make_tables.py` | report Table 2 from `results/limits.json` (`latex/tables/results_table.tex`) |
| `scripts/make_all.sh` | fetch data → tests → limits → figures → table → PDF |
| `scripts/fetch_ext_data.sh` | external tables into `data/ext/` (git-ignored): DarkELF (phonon DOS, Z_ion, GPAW ELF, Mermin ELF), QCDark2 `Si_comp.h5` (+ `Ge_comp.h5`, `GaAs_comp.h5` for the onset calibration), Yubero oscillators |
| `scripts/build_optical_v2.py` | measured Si optical table at 130 K from `data/optical_refs/` (refractiveindex.info, CC0) + Mermin fit |
| `audit/` | audit and validation scripts (`validation_*.py`, `sum_rule_optical.py`, `plot_validation.py`), digitised curves and measured tables in `audit/ref/`, results `*.json`; summary `VALIDATION.md` |
| `scripts/plot_models.py` | figures in `latex/figures/` |
| `tests/test_ldm.py` | 19 tests: cross-checks against `millicharge/mcp` and `dmtargets.rates`, analytic limits, phonon Migdal vs free ion and vs 2210.06490 Fig. 3, SIMP band, generated table, CLs and classical fit, quenching data, η vs MC, optical sum rule, overburden vs DAMIC-M |
| `data/Si_eps_optical_130K_v2.dat` | Si optical constants at 130 K from measurements (default) |
| `data/Si_eps_optical_130K.dat` | old CCDarkSens table (fails the measurements and the f-sum rule; kept for comparison) |

## Use

```bash
source scripts/env.sh                                   # CCD, ROOTPY, DMT_WORK, ...
python research/ldm_models/scripts/run_limits.py --list
python research/ldm_models/scripts/run_limits.py --configs idm_exo10,hp_heavy,edm,fabs [--analyses pattern_lowdc,ne20_dc1e3] [--variant p100K]
python research/ldm_models/scripts/plot_models.py
bash research/ldm_models/scripts/fetch_ext_data.sh             # once: DarkELF tables for the phonon Migdal and tests
python -m pytest -q research/ldm_models/tests
```

- Rate grids and ROOT files go to `$DMT_WORK/ldm/<config>/`.
- To add a model, write `spec(m_MeV, resp) -> (E, dR/dE)` at a reference coupling and register it in `CONFIGS`.
- One scan takes about 1 min.

## Configurations

| name | model | coupling axis |
|---|---|---|
| `elastic_heavy` | reference heavy-mediator DM-e | σ̄e |
| `idm_exo{2,5,10,20,50}` | exothermic pseudo-Dirac iDM, δ = −2 … −50 eV | f₂ σ̄e |
| `idm_endo{1,3,10}` | endothermic iDM, δ = +1, +3, +10 eV | σ̄e |
| `hp_heavy` | Higgs portal: Migdal + nuclear recoil + electron | σn |
| `hp_migdal_only` | Higgs portal: Migdal alone (impulse approximation) | σn |
| `hp_migdal_phonon` | Higgs portal: phonon-aware Migdal (`_130K`: lattice at 130 K; `_dftk`: k ≤ 5 Å⁻¹ systematic) | σn |
| `hp_heavy_phonon` | Higgs portal: phonon-aware Migdal + nuclear recoil + electron | σn |
| `edm` | electric-dipole DM, \|F\|² = (αm_e/q)² | σ̄e |
| `fabs` | fermionic absorption, 1.2–20 keV | σe = m²/(4πΛ⁴) |

## Silicon ionization model (2026-12-06)
Headline limits, tables and figures use the CCDarkSens default Si ionization `p100K` (keys `<config>|pattern_lowdc@p100K`, run with
`--variant p100K`). The `cascade_mc` table of the main project (keys `<config>|pattern_lowdc`) is for materials without a measured
yield; for Si it is optimistic by up to 1.5 (pair energy 3.42 vs measured 3.75 eV) and is kept as a cross-check.
`scripts/plot_models.py` (AN) and `scripts/make_tables.py` (--analysis) select the headline key.
