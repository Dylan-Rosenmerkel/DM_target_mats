# CLAUDE.md

**Start every session by reading `HANDOFF.md`.** It holds the project state, the user's preferences, the
in-progress DFT work and the ordered next steps. Update it whenever a milestone completes, and before
stopping.

Quick facts:
- Goal: find and characterize materials sensitive to sub-GeV (keV–MeV) dark matter for the JHU Skipper-CCD
  program.
- Write-ups: LaTeX for Overleaf in `latex/` (running logbook `latex/sections/00_logbook.tex`); notebooks in
  `notebooks/`; markdown in `docs/theory/`.
- Code: `src/dmtargets/` (tests: `python -m pytest src/tests`). DFT: `dft/SrSn2As2/` (Quantum ESPRESSO 7.3.1).
- Environment setup (QE from source, LaTeX, Python deps): `bash scripts/setup_env.sh`. Do **not** use the apt
  quantum-espresso 6.7 package.
- Explain basic → advanced, push periodically, keep exploration in a scratchpad until it is concrete.
