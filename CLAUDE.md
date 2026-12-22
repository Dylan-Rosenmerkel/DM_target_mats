# CLAUDE.md

**Start every session by reading `HANDOFF.md`.** It holds the project state, the user's preferences, the
in-progress DFT work and the ordered next steps. Update it whenever a milestone completes, and before
stopping.

Quick facts:
- Goal: find and characterize materials sensitive to sub-GeV (keV–MeV) dark matter for the JHU Skipper-CCD
  program.
- Write-ups: LaTeX for Overleaf in `latex/` (running logbook `latex/sections/00_logbook.tex`); notebooks in
  `notebooks/`; markdown in `docs/theory/`.
- `exploration/`: DFT Studio (a web page for running DFT and reading results), open physics questions, DFT speed study. Own tests
  (`python -m pytest exploration/dft_studio/tests`) and own formatting rules; start with `exploration/README.md`.
- Code: `src/dmtargets/` (tests: `python -m pytest src/tests`). DFT: `dft/SrSn2As2/` (Quantum ESPRESSO 7.3.1).
- Environment setup: INSTALL.md. `bash scripts/install.sh [python ccdarksens dft gw latex | all]`, then `source scripts/env.sh`.
  All machine paths come from env vars (scripts/env.sh, src/dmtargets/paths.py: DMT_WORK, DMT_OPT, CCD, ROOTPY, QE_BIN, ...):
  never hard-code /home/... or ~/work in new code; use `dmtargets.paths` / `dmt_expand()`. Do **not** use the apt
  quantum-espresso 6.7 package.
- Explain basic → advanced, push periodically, keep exploration in a scratchpad until it is concrete.
