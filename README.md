# DM_target_mats

Materials discovery for **light (keV–GeV) dark-matter detection**: narrow-gap,
Dirac/topological and spin-orbit-gapped targets for the JHU/APL Skipper-CCD program.

## Layout
| Path | Contents |
|---|---|
| `docs/` | Literature PDFs (by topic), CCD discovery summary, group meeting slides |
| `docs/theory/00_literature_notes.md` | Notes on every paper in `docs/` |
| `docs/theory/01_light_dm_models.md` | Light-DM benchmark models and what each needs from a material |
| `docs/theory/02_material_criteria.md` | Gates, figures of merit, and the DFT/many-body checklist |
| `docs/theory/03_calculations.md` | Methods, validation and results of our model calculations |
| `docs/theory/04_group_slides_review.md` | Review of the Jan/May 2026 materials-discovery slides |
| `docs/theory/rate_validation_darkelf.md` | Rate-code validation against DarkELF (Si, Ge, GaAs) |
| `docs/theory/validation_summary.md` | Validation status of the pipeline: validated / provisional / pending |
| `latex/` | LaTeX write-up for Overleaf: logbook, chapters and technical reports T1–T6 (`latex/parts/`; T6 = validation on known semiconductors) |
| `src/dmtargets/` | Python library: halo, kinematics, dielectric/ELF models, rates, thermal, dopants, radioactivity |
| `src/analysis/` | Scripts that produce `data/calculations/` and `docs/theory/figures/` |
| `src/tests/` | `python -m pytest src/tests` |
| `exploration/` | [DFT Studio](exploration/dft_studio/README.md) (a web page for running DFT and reading results), open physics questions, DFT speed study |

## Quick start
Installing on a new machine: **[INSTALL.md](INSTALL.md)**. Every location is configurable, and there is one command per layer:
core Python and PCC models, CCDarkSens, DFT, GW, LaTeX.
```bash
bash scripts/install.sh python ccdarksens     # core + CCDarkSens limit scans (add dft / gw / latex as needed, or "all")
source scripts/env.sh                         # in every new shell
python scripts/check_install.py               # what is installed / what can run
bash scripts/smoke_test.sh core pcc ccdarksens
python -m pytest src/tests
```
