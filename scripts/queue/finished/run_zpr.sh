#!/bin/bash
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export GPAW_SETUP_PATH=$DMT_OPT/gpaw-setups OMP_NUM_THREADS=1
R=$DMT_REPO; mkdir -p $DMT_WORK/zpr && cd $DMT_WORK/zpr
mpiexec --allow-run-as-root -n 3 gpaw python $R/dft/SrSn2As2/zpr_run.py >> zpr.log 2>&1; echo "ZPRDONE $?" >> zpr.log
