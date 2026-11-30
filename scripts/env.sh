# Source this file (bash/zsh) to set every machine-specific location used by the repository (see INSTALL.md):
#     source scripts/env.sh
# Same names and defaults as src/dmtargets/paths.py. Override any of them in <repo>/local_env.sh (git-ignored) or in the
# environment before sourcing. Safe to source more than once.
if [ -n "${BASH_SOURCE[0]:-}" ]; then _dmt_here="${BASH_SOURCE[0]}"; else _dmt_here="${(%):-%x}"; fi   # bash, then zsh
export DMT_REPO="${DMT_REPO:-$(cd "$(dirname "$_dmt_here")/.." && pwd)}"
[ -f "$DMT_REPO/local_env.sh" ] && . "$DMT_REPO/local_env.sh"
export DMT_WORK="${DMT_WORK:-$HOME/work}"
export DMT_OPT="${DMT_OPT:-$HOME/opt}"
export QE_BIN="${QE_BIN:-$DMT_OPT/qe/bin}"
export QE_XC_BIN="${QE_XC_BIN:-$DMT_OPT/qe_xc/bin}"
export WANNIER90_X="${WANNIER90_X:-$DMT_OPT/wannier90/wannier90.x}"
export YAMBO_BIN="${YAMBO_BIN:-$DMT_OPT/yambo_src/yambo-5.2.4-sio/bin}"
export GPAW_SETUP_PATH="${GPAW_SETUP_PATH:-$DMT_OPT/gpaw-setups}"
export GPAW_SL_SITE="${GPAW_SL_SITE:-$DMT_OPT/gpaw_sl/site}"
export MAMBA_ROOT="${MAMBA_ROOT:-$DMT_OPT/mamba}"
export CCD="${CCD:-$DMT_WORK/ccd_build/src}"
export ROOTPY="${ROOTPY:-$MAMBA_ROOT/root/envs/ccd/bin/python}"
export CCDARKSENS_ROOT="${CCDARKSENS_ROOT:-$CCD}"
# MPI launcher for scripts that start MPI jobs themselves (Open MPI as root needs --allow-run-as-root)
if [ -z "${DMT_MPIRUN:-}" ]; then
  if [ "$(id -u)" = 0 ] && mpirun --version 2>/dev/null | grep -q "Open MPI"; then export DMT_MPIRUN="mpirun --allow-run-as-root"; else export DMT_MPIRUN=mpirun; fi
fi
export QCDARK2_DIR="${QCDARK2_DIR:-$DMT_WORK/ext/qcdark2}"
# the repository's Python packages (dmtargets, dmchain, dftkit) without `pip install -e .`
case ":${PYTHONPATH:-}:" in *":$DMT_REPO/src:"*) ;; *) export PYTHONPATH="$DMT_REPO/src${PYTHONPATH:+:$PYTHONPATH}";; esac
# the Python environment made by scripts/install.sh, if there is one and none is active
if [ -z "${VIRTUAL_ENV:-}" ] && [ -z "${CONDA_PREFIX:-}" ] && [ -f "$DMT_REPO/.venv/bin/activate" ]; then . "$DMT_REPO/.venv/bin/activate"; fi
mkdir -p "$DMT_WORK"
unset _dmt_here
