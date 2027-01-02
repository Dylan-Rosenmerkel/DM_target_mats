#!/bin/bash
# Queue 48 (2026-11-27): audit O1, spin polarization + spin-orbit check of the decisive Pb barrier (quartz ring window). Log ~/work/queue48.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue48.log; }
if ! python3 -c "import json,sys; d=json.load(open('data/benchmarks/pb_spin_soc_check.json')); sys.exit(0 if 'barrier' in d else 1)" 2>/dev/null; then
  log "spin/soc check start"
  mpiexec --allow-run-as-root -x OMP_NUM_THREADS=1 -x OPENBLAS_NUM_THREADS=1 -n 3 gpaw python dft/pb_migration/pb_spin_soc_check.py >> $DMT_WORK/q48.log 2>&1 && log "spin/soc check done" || log "spin/soc check FAILED"
fi
log "queue 48 finished"
