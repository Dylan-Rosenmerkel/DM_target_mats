#!/bin/bash
# Queue 43 (2026-11-27): Pb migration barrier along the alpha-quartz c-axis channel, rerun with the corrected quartz structure
# (queue 42 B's quartz run used a malformed cell and was stopped). Log ~/work/queue43.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue43.log; }
if ! python3 -c "import json,sys; d=json.load(open('data/benchmarks/pb_migration.json')); sys.exit(0 if 'quartz' in d['paths'] else 1)" 2>/dev/null; then
  log "quartz start"
  mpiexec --allow-run-as-root -x OMP_NUM_THREADS=1 -x OPENBLAS_NUM_THREADS=1 -n 3 gpaw python dft/pb_migration/pb_barriers.py quartz >> $DMT_WORK/q43.log 2>&1 && log "quartz done" || log "quartz FAILED"
fi
log "queue 43 finished"
