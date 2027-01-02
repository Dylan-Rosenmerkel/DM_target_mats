#!/usr/bin/env bash
# Rebuild everything in research/ldm_models from a clean checkout (audit item C7):
#   external tables -> tests -> rate grids + CCDarkSens scans (all configs) -> figures -> report table -> PDF.
# Usage: bash research/ldm_models/scripts/make_all.sh [--skip-limits] [--configs a,b,c] [--analyses pattern_lowdc]
# Limits for all configs take ~1 min each (about 25 min in total, single process); set OMP_NUM_THREADS to bound the cores.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"; RM="$(cd "$HERE/.." && pwd)"; REPO="$(cd "$RM/../.." && pwd)"
SKIP=0; CONFIGS=""; ANALYSES="pattern_lowdc"
while [ $# -gt 0 ]; do
  case "$1" in
    --skip-limits) SKIP=1 ;;
    --configs) CONFIGS="$2"; shift ;;
    --analyses) ANALYSES="$2"; shift ;;
    *) echo "unknown option $1"; exit 2 ;;
  esac; shift
done
source "$REPO/scripts/env.sh" >/dev/null
[ -f "$RM/data/ext/Si_comp.h5" ] || bash "$HERE/fetch_ext_data.sh"
python "$HERE/build_optical_v2.py"
python -m pytest -q "$RM/tests"
if [ "$SKIP" = 0 ]; then
  [ -n "$CONFIGS" ] || CONFIGS="$(python "$HERE/run_limits.py" --list | cut -d' ' -f1 | paste -sd, -)"
  python -W ignore "$HERE/run_limits.py" --configs "$CONFIGS" --analyses "$ANALYSES"
fi
python -W ignore "$HERE/plot_models.py"
python "$HERE/make_tables.py" --analysis "${ANALYSES%%,*}"
cd "$RM/latex" && latexmk -pdf -interaction=nonstopmode -quiet ldm_report.tex
echo "make_all: done -> $RM/latex/ldm_report.pdf"
