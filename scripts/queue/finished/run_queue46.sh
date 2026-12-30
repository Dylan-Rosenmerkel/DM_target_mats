#!/bin/bash
# Queue 46 (2026-11-27): Pb2+ sideways hop through the quartz ring window (quartz_x_q2). The neutral-atom window barrier (1.96 eV) is
# the basis of "210Pb stays in the outer oxide"; Pb2+ is much smaller (ionic radius ~1.2 A), so its window barrier must be checked.
# Runs with 3 MPI ranks alongside queue 45 (single-core python). Waits for queue 44. Log ~/work/queue46.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue46.log; }
until tail -n1 $DMT_WORK/queue44.log 2>/dev/null | grep -q "queue 44 finished"; do sleep 120; done
p=quartz_x_q2
if ! python3 -c "import json,sys; d=json.load(open('data/benchmarks/pb_migration.json')); sys.exit(0 if '$p' in d['paths'] else 1)" 2>/dev/null; then
  log "$p start"
  mpiexec --allow-run-as-root -x OMP_NUM_THREADS=1 -x OPENBLAS_NUM_THREADS=1 -n 3 gpaw python dft/pb_migration/pb_barriers.py $p >> $DMT_WORK/q46.log 2>&1 && log "$p done" || log "$p FAILED"
fi
log "queue 46 finished"
