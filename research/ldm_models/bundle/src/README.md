# Light-dark-matter models for silicon Skipper-CCDs, through CCDarkSens

This folder has one notebook per model. Each notebook explains the physics and the
rate formula, shows how the code evaluates it, and shows how the resulting spectrum goes into a CCDarkSens scan. It also plots the
report's limits and recomputes one limit from the published DAMIC-M 2025 data as a check. Familiarity with CCDarkSens is assumed.

| notebook | model | limit on |
|---|---|---|
| `01_higgs_portal` | scalar mixing with the Higgs; phonon-aware Migdal effect + quenched nuclear recoils | σ_n (SI DM-nucleon) |
| `02_inelastic_dm` | pseudo-Dirac DM with eV splittings, exo- and endothermic | f·σ̄_e, and y for the thermal model |
| `03_electric_dipole_dm` | DM with an electric dipole moment, \|F\|² = (αm_e/q)² | σ̄_e, D |
| `04_bosonic_absorption` | vector DM (dark photon, B−L, L_e) and ALP absorption | κ = g_e/e, g_aee |
| `05_fermionic_absorption` | keV fermion absorbed as χ e → ν e | σ_e, Λ |

## Getting started

```
pip install -r requirements.txt     # numpy, scipy, matplotlib, h5py, jupyter
python fetch_data.py                # two small DarkELF tables, needed only by notebook 01 (not redistributed here)
jupyter lab notebooks/
```

The notebooks are stored with their outputs, so they can be read without running anything. They find the code through the relative
path `..`, so run them from `notebooks/`.

## How the models enter CCDarkSens (no CCDarkSens changes)

CCDarkSens's stock model type `dm_electron` reads complete dR/dE tables from `rates_dir` through `filename_template`. The
code that produced them makes no difference to it. `ldm/bridge.py`:

* `write_rate_grid(spec, tag, masses_MeV, couplings, dir)` writes one CSV per (mass, coupling) in the usual contract
  (`dRdE_Si_<tag>_m<mass>_s<coupling>.csv`, columns `E,dRdE`, events/kg/yr/eV). Every model is linear in one coupling, so the spectrum
  is computed once per mass and rescaled. The axis is still called `sigma_e_cm2`, but it holds the model's coupling (σ_n, f·σ̄_e,
  κ², g_aee², ...).
* `make_scan_config(CCDARKSENS_ROOT, ...)` loads `configs/examples/dm_electron_heavy_projection_1kgyear.json` and replaces only its
  `model` block. It sets a 0.01 eV energy step up to 50 eV, because the stock 0.09 eV bins would miss narrow lines.
* `run_scan(cfg, path, CCDARKSENS_ROOT)` runs `build/ccdarksens_scan_generic`; `read_limit(outdir)` reads the 90 % CL curve (PyROOT,
  or a Python given by `$ROOTPY`).

To rerun a model's scan, set `CCDARKSENS_ROOT` and `RUN_SCAN = True` in its notebook. A full grid takes seconds to a minute. Checked:
this route reproduces the report's projections exactly. By default the p100K table gets an exact single-pair step at the gap
(`bridge.threshold_table`, as in the report); with `ionization='stock'` the unmodified CCDarkSens table changes the limits by
at most 0.2 % (sub-MeV elastic scattering) and by nothing above 1 MeV.

## Contents

```
notebooks/                    01-05, executed
ldm/                          the model code
  core.py                     loss-function rate: any form factor, inelastic kinematics, excited fraction
  higgs_portal.py             couplings, nuclear recoils + quenching, impulse-approximation Migdal
  migdal_phonon.py            phonon-aware Migdal effect (lattice structure factor)
  inelastic.py, absorption.py, fermionic_absorption.py
  simp.py, overburden.py      SIMP/ELDER band and Earth-shielding ceiling (kept for completeness; not used in the report)
  bridge.py                   rate grids + scan configuration for CCDarkSens
  recast.py                   limits from the published DAMIC-M 2025 data for any spectrum
  _vendor/                    rate kernel and constants shared with the authors' other code
data/
  ext/Si_comp.h5              QCDark2 Si dielectric function (Dreyer et al., arXiv:2603.12326; CC0)
  Si_eps_optical_130K_v2.dat  measured Si optical constants at 130 K (compiled, see the file header and report Sec. 2.2)
  p100K_table.csv             Ramanathan & Kurinsky 2020 charge yield, as shipped with CCDarkSens
  kuflik1706_fig3_*.csv       SIMP/ELDER band edges, digitised from arXiv:1706.05381 Fig. 3 (used by simp.py only)
  ref/                        Si quenching measurements (IMPACT 2023, Chavarria 2016, Izraelevitch 2017)
  previous_limits/            DAMIC-M 2025 published limits (Migdal: mass in MeV; DM-e heavy: MeV; hidden photon: eV)
  existing_limits/            other experiments' limits on the same quantities, drawn for comparison (units and sources: its README)
results/
  projections_1kgyr.json      the report's 1 kg-yr projections ("UL": CCDarkSens profile likelihood, "UL_classical": CL_s+b)
  damicm2025_recasts.json     limits from the published DAMIC-M 2025 data (this work)
  sensei2023_recasts.json     the same recast on the SENSEI at SNOLAB 2023 data, for inelastic and electric-dipole DM (this work)
```

Docstrings occasionally cite notes, tests or scripts (`docs/lit/...`, `tests/...`, `scripts/...`) in the authors' repository. They
are not needed to run the notebooks.

Conventions: Si response is QCDark2. Halo for projections: ρ = 0.3 GeV/cm³, v0 = 238, vE = 253.7, vesc = 544 km/s (CCDarkSens).
Halo for the DAMIC-M recasts: vE = 250.2 km/s, as in their paper. Projection = CCDarkSens 1 kg-yr pattern analysis with dark
current 4.1e-4 e⁻/pixel/yr. Masses in all result files are in MeV.
