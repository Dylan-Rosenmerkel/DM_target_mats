# `research/ldm_models`: light-DM models beyond the standard benchmarks (Higgs portal, inelastic DM, SIMP/ELDER, ...)

Research folder, separate from the main package (`src/dmtargets`) and from CCDarkSens. CCDarkSens is only **called**: its
compiled scan reads rate tables written here, and no CCDarkSens source or config is modified.

**Report:** `latex/ldm_report.pdf`, covering the physics, the math of each interaction, the implementation, the limits and the references.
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
measured Si optical constants at 130 K.

## Layout

| path | content |
|---|---|
| `ldm/core.py` | generic rate (massive mediator, inelastic kinematics, excited fraction), q window, simple n_e model |
| `ldm/higgs_portal.py` | Higgs-portal couplings, σ̄e/σn, nuclear recoils (Lindhard), Migdal from W with Z_ion(k) |
| `ldm/inelastic.py` | pseudo-Dirac iDM (dark photon): endo/exothermic spectra, thresholds |
| `ldm/simp.py` | SIMP band: ELDER line (1706.05381 Fig. 3), complex-scalar freeze-out line, SIMP ε window |
| `ldm/overburden.py` | large-σ ceiling under Modane (electronic + screened nuclear stopping) |
| `ldm/absorption.py` | B−L / L_e vector and ALP absorption (Mitridate et al. 2106.12586) |
| `ldm/fermionic_absorption.py` | χ e → ν e from the loss function (Dror et al. 2011.01940 normalisation) |
| `ldm/ccdarksens.py` | rate grids in the CCDarkSens contract + C++ profile-likelihood scan (pass-through model type) |
| `scripts/run_limits.py` | configurations → grids → scans → `results/limits.json` |
| `scripts/plot_models.py` | figures in `latex/figures/` |
| `tests/test_ldm.py` | 8 tests: cross-checks against `millicharge/mcp` and `dmtargets.rates`, analytic limits |
| `data/Si_eps_optical_130K.dat` | Si optical constants at 130 K (CCDarkSens `utils/build_si_optical_limit.py` output, path redirected) |

## Use

```bash
source scripts/env.sh                                   # CCD, ROOTPY, DMT_WORK, ...
python research/ldm_models/scripts/run_limits.py --list
python research/ldm_models/scripts/run_limits.py --configs idm_exo10,hp_heavy,edm,fabs [--analyses pattern_lowdc,ne20_dc1e3]
python research/ldm_models/scripts/plot_models.py
python -m pytest -q research/ldm_models/tests
cd research/ldm_models/latex && latexmk -pdf ldm_report.tex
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
| `hp_migdal_only` | Higgs portal: Migdal alone | σn |
| `edm` | electric-dipole DM, \|F\|² = (αm_e/q)² | σ̄e |
| `fabs` | fermionic absorption, 1.2–20 keV | σe = m²/(4πΛ⁴) |
