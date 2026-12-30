# CCDarkSens integration

Drop-in pieces that let CCDarkSens (branch `ccdarksens` of this repository; upstream github.com/Diegocami97/CCDarkSens) compute
DM–electron rates from our DFT loss functions. Design and validation: `docs/theory/ccdarksens_integration.md`.

- `python/ccdarkphys/elf/`: new backend `elf` (copy into `<CCDarkSens>/python/ccdarkphys/`).
- `patches/0001-grid-generator-elf-backend.patch`: `git apply` in the CCDarkSens tree (adds `backend: "elf"` and `elf_h5`).
- `elf_generate_example.json`: example rate-grid config.
- `test_elf_backend.py`: regression test against `dmtargets.rates` (worst deviation 0.61 % on DarkELF's Si table).

The material input is a dmtargets material response package (`*.mrp.h5`), written by `python -m dmchain run specs/<material>.yaml`
(`src/dmchain/`) or by the adapters in `src/dmtargets/material_response.py`.

## Light-dark-matter model backends (patch 0009)

Eight models from the report *Light-dark-matter models for silicon Skipper-CCDs* (`research/ldm_models`), in the format of the stock
backends (`python/ccdarkphys/<model>/entry.py` with `compute_dRdE(...) -> {E_eV, dRdE_kg_year_eV, meta}` and a CLI), a grid driver in
the format of `utils/migdal_generate_grid.py`, and example configs. **No C++ changes:** each model is read by an existing model type.

| backend (`python/ccdarkphys/`) | model | scan `model.type` | mass / coupling axes | example configs (`configs/ldm/`) |
|---|---|---|---|---|
| `higgs_portal` | Higgs-portal scalar: phonon-aware Migdal + quenched nuclear recoils + electrons | `migdal` | `mchi_MeV` / `sigma_n_cm2` | `higgs_portal_*` |
| `inelastic` | pseudo-Dirac DM, eV splitting `delta_eV` | `dm_electron` | `mchi_MeV` / `sigma_e_cm2` = f·σ̄_e | `inelastic_exo10_*` |
| `electric_dipole` | electric-dipole DM, \|F\|² = (αm_e/q)² | `dm_electron` | `mchi_MeV` / `sigma_e_cm2` = σ̄_e | `electric_dipole_*` |
| `magnetic_dipole` | magnetic-dipole DM (NR operators O1, O4, O5, O6) | `dm_electron` | `mchi_MeV` / `sigma_e_cm2` = σ̄_e (→ g/Λ, μ/μ_B via `entry.coupling_from_sigma`, `mu_over_muB`) | `magnetic_dipole_*` |
| `anapole` | anapole DM (NR operators O8, O9) | `dm_electron` | `mchi_MeV` / `sigma_e_cm2` = σ̄_e (→ g/Λ² via `entry.coupling_from_sigma`) | `anapole_*` |
| `fermionic_absorption` | χ e → ν e, vector operator | `dm_electron` | `mchi_MeV` (keV values) / `sigma_e_cm2` | `fermionic_absorption_*` |
| `vector_absorption` | dark photon, B−L, L_e absorption | `dark_photon` | `mA_eV` / `epsilon` = κ = g_e/e | `vector_absorption_*` |
| `alp_absorption` | ALP absorption | `dark_photon` | `mA_eV` / `epsilon` = g_aee | `alp_absorption_*` |

Shared physics: `python/ccdarkphys/ldm_common/` (the report's code, vendored; Si optical constants and quenching data included).
`ldm_common/eft.py` is the non-relativistic spin-EFT (operators O1–O11, Catena et al. arXiv:1912.08204 coefficients). For Si the spin
operators are exact on the density response (unscreened for electron-spin terms); the electron-velocity (current) part of O5/O8 is added
as a correction factor from the QEdark-EFT Si responses (Catena et al. arXiv:2105.02233, via the DEDD emulator arXiv:2403.07053), and the
response above q = 93 keV is continued with the impulse approximation (Biggs et al. Compton profiles).

Install and run (in the CCDarkSens tree):

```
git apply <DM_target_mats>/integrations/ccdarksens/patches/0009-ldm-model-backends.patch
export CCDARK_SENS_QCDARK2_EPSILON=/path/to/Si_comp.h5     # QCDark2 Si dielectric (same file as the qcdark2 backend)
export CCDARK_SENS_DARKELF_DIR=/path/to/DarkELF            # higgs_portal only: reads data/Si/Si_pDoS.dat (no DarkELF code is run)
python3 utils/ldm_generate_grid.py configs/ldm/inelastic_exo10_generate.json
build/ccdarksens_scan_generic configs/ldm/inelastic_exo10_projection_1kgyear.json
```

Each `*_projection_1kgyear.json` is `configs/examples/dm_electron_heavy_projection_1kgyear.json` (the pattern analysis of every report
limit, absorption included; the stock `absorption_si_projection_1kgyear.json` is an n_e-space analysis with 9x the dark current and
gives limits up to 30 % different) with only the `model` block replaced: 0.01 eV bins to 50 eV, because absorption lines and the
inelastic line feature are narrow. The report's limits additionally use the p100K table with an exact single-pair step at the gap; with
the stock table they change by at most 0.2 % (sub-MeV) and not at all above 1 MeV. Validation: `test_ldm_backends.py`.
