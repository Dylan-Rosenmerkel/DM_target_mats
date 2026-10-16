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
| `src/dmtargets/` | Python library: halo, kinematics, dielectric/ELF models, rates, thermal, dopants, radioactivity |
| `src/analysis/` | Scripts that produce `data/calculations/` and `docs/theory/figures/` |
| `src/tests/` | `python -m pytest src/tests` |

## Quick start
```bash
pip install -r requirements.txt
python -m pytest src/tests
python src/analysis/s1_kin_thermal.py      # kinematics, thermal floor, dopant table
python src/analysis/make_figs.py           # rebuild figures from data/calculations
```
