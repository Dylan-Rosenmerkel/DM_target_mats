#!/bin/bash
# Queue 9 (2026-10-29): yield round 6 (effective-mass carriers, 1 core) || SrSn2Sb2 through the full chain as a new material (4 cores).
set -u
Q=~/work/q9; mkdir -p $Q; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue9.log; }
step(){ local n=$1; shift; [ -f $Q/$n.done ] && { log "$n already done"; return 0; }; log "$n start"; if "$@" >> ~/work/queue9_$n.log 2>&1; then touch $Q/$n.done; log "$n done"; else log "$n FAILED (see ~/work/queue9_$n.log)"; fi; }
cd /home/user/DM_target_mats/src/analysis
( step yieldfit6 nice -n 5 python yield_fit_v6.py ) &
FIT=$!
cd /home/user/DM_target_mats/src
step srsn2sb2 python -m dmchain run ../specs/SrSn2Sb2_newmaterial.yaml
wait $FIT
log "queue 9 finished"
