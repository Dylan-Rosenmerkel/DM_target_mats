# DM_target_mats

Materials discovery for **light (keV–GeV) dark-matter detection** with skipper CCDs: narrow-gap, Dirac/topological and
spin-orbit-gapped targets, and the silicon detector physics needed to compare them (charge yield, diffusion, partial charge
collection, backgrounds).

## Quick start

Full instructions, one command per layer: **[INSTALL.md](INSTALL.md)**.

```bash
bash scripts/install.sh python ccdarksens     # core + CCDarkSens limit scans (add dft / gw / latex as needed, or "all")
source scripts/env.sh                         # in every new shell; sets all machine paths
python scripts/check_install.py               # what is installed and what can run
bash scripts/smoke_test.sh core pcc ccdarksens
python -m pytest src/tests
python -m dmchain run specs/Si.yaml           # structure -> loss function -> rates -> limits for one material
```

## Layout

| Path | Contents |
|---|---|
| `src/dmtargets/` | Library: halo, kinematics, loss functions, rates, ionization, transport, charge collection |
| `src/dftkit/` | DFT helpers: relaxation, gaps, response, Wannier, zero-point renormalisation |
| `src/dmchain/`, `specs/` | One-command chain (`python -m dmchain`) and its material input files |
| `src/analysis/` | Stand-alone analysis and figure scripts, listed in its [README](src/analysis/README.md) |
| `src/tests/` | Tests of the library and the queue scripts |
| `dft/` | Quantum ESPRESSO, EPW, GPAW inputs and compact outputs, by material |
| `integrations/ccdarksens/` | Our backends, patches and scan templates for CCDarkSens |
| `data/benchmarks/`, `data/calculations/` | Results of the analysis scripts |
| `data/dmchain/` | Chain outputs, `<material>/<variant>/` |
| `data/pcc/`, `data/si_ionization/` | Charge collection and silicon ionization results |
| `research/pcc_firstprinciples/` | The CCD back contact from first principles |
| `research/ldm_models/` | Dark-matter models beyond the standard benchmarks |
| `research/interfaces/`, `research/deep_acceptors/` | Absorbers on silicon; deep acceptors as a sub-gap target |
| `millicharge/`, `doped_si/` | Halo millicharged particles; doped silicon |
| `latex/` | Write-ups (Overleaf project) and figures |
| `docs/theory/` | Derivations, methods and validation notes; start with `validation_summary.md` |
| `docs/literature/`, `docs/meetings/` | Papers by topic; group slides |
| `docs/plans/`, `docs/audits/`, `docs/archive/` | Plans, audits and the older project log |
| `scripts/` | Installation, checks, and `queue/` (long calculations; finished ones in `queue/finished/`) |

`HANDOFF.md` is the current project log.

## Conventions

- No machine paths in code: use `scripts/env.sh` and `dmtargets.paths`.
- This repository is public. Collaboration data, paper drafts and raw outputs stay out; see `.gitignore`.
- Not tracked because scripts regenerate them: logs, scan configurations (`configs/_*.json`), the Overleaf zip
  (`scripts/make_overleaf_zip.sh`), raw Monte Carlo output.
