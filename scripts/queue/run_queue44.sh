#!/bin/bash
# Queue 44 (2026-11-27): Pb migration, next steps after queue 43: beta-Si3N4 c channel (si3n4), sideways hop between quartz channels
# through the ring window (quartz_x; proxy for amorphous SiO2), Pb2+ along the quartz channel (quartz_q2). Log ~/work/queue44.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; R=/home/user/DM_target_mats; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue44.log; }
for p in si3n4 quartz_x quartz_q2; do
  python3 -c "import json,sys; d=json.load(open('data/benchmarks/pb_migration.json')); sys.exit(0 if '$p' in d['paths'] else 1)" 2>/dev/null && continue
  log "$p start"
  mpiexec --allow-run-as-root -x OMP_NUM_THREADS=1 -x OPENBLAS_NUM_THREADS=1 -n 4 gpaw python dft/pb_migration/pb_barriers.py $p >> ~/work/q44.log 2>&1 && log "$p done" || log "$p FAILED"
done
log "queue 44 finished"
