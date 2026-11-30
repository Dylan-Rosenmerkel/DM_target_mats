#!/bin/bash
# One-command installer for a new machine (INSTALL.md). Run from anywhere; installs only what you ask for.
#
#   bash scripts/install.sh                    # = python: Python env + the repo's packages (PCC models, dmtargets, figures, tests)
#   bash scripts/install.sh python ccdarksens  # + CCDarkSens (ROOT via conda-forge) for limit scans
#   bash scripts/install.sh all                # python ccdarksens dft gw latex
#
# Components
#   python      .venv in the repository (or the active venv/conda env) + `pip install -e .` (core). Add `dft` for the DFT packages.
#   ccdarksens  scripts/setup_ccdarksens.sh (micromamba env with ROOT, patched CCDarkSens build in $CCD)
#   dft         system libraries (apt or Homebrew), `pip install -e .[dft,docs]` (GPAW, ASE, PySCF, phonopy, ...),
#               Quantum ESPRESSO 7.3.1 + Wannier90 3.1.0 from source, GPAW setups (scripts/setup_env.sh)
#   gw          GPAW with ScaLAPACK + Yambo 5.2.4 from source (scripts/setup_env.sh gw)          [Linux]
#   latex       TeX Live packages for latex/ (apt or a note for macOS)
# Options (environment): DMT_WORK, DMT_OPT, ... (scripts/env.sh / local_env.sh), DMT_JOBS (build parallelism),
#   DMT_PYTHON (interpreter for the venv, default python3), DMT_NO_VENV=1 (install into the current interpreter).
# Afterwards: bash scripts/smoke_test.sh [core pcc ccdarksens dft gw]  and  python scripts/check_install.py
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/scripts/env.sh"
R=$DMT_REPO; cd "$R"
comps=("$@"); [ ${#comps[@]} -eq 0 ] && comps=(python); [ "${comps[0]}" = all ] && comps=(python ccdarksens dft gw latex)
has(){ for c in "${comps[@]}"; do [ "$c" = "$1" ] && return 0; done; return 1; }
say(){ echo; echo "=== [install] $*"; }
OS=$(uname -s)

# ---- python environment
PY=${DMT_PYTHON:-python3}
if has python || has dft; then
  if [ -z "${VIRTUAL_ENV:-}" ] && [ -z "${CONDA_PREFIX:-}" ] && [ "${DMT_NO_VENV:-0}" != 1 ]; then
    if [ ! -x "$R/.venv/bin/python" ]; then
      say "creating $R/.venv with $($PY --version 2>&1)"
      "$PY" -m venv "$R/.venv"
    fi
    . "$R/.venv/bin/activate"
  fi
  PY=python; "$PY" -m pip install -q --upgrade pip
  say "pip install -e . (core)"
  "$PY" -m pip install -q -e "$R"
fi

# ---- CCDarkSens
if has ccdarksens; then
  say "CCDarkSens"
  bash "$R/scripts/setup_ccdarksens.sh"
fi

# ---- DFT stack (system libraries, Python DFT packages, QE, Wannier90, GPAW setups) and GW tools
if has dft; then
  say "DFT stack"
  bash "$R/scripts/setup_env.sh" dft
  "$PY" -m pip install -q -e "$R[dft,docs]"
  bash "$R/scripts/setup_env.sh" setups
fi
if has gw; then
  say "GW tools (GPAW-ScaLAPACK, Yambo)"
  bash "$R/scripts/setup_env.sh" gw
fi
if has latex; then
  say "LaTeX"
  bash "$R/scripts/setup_env.sh" latex
fi

say "done. Next:"
echo "  source scripts/env.sh                       # in every new shell (sets paths, activates .venv)"
echo "  python scripts/check_install.py             # what is installed / missing"
echo "  bash scripts/smoke_test.sh core pcc ${comps[*]/python/}"
