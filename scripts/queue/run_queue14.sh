#!/bin/bash
# Queue 14 (2026-11-03): if queue 13's SrSn2As2 run fails (repeated OOM kills in the long r2SCAN-D4 relaxations), rerun it up to 4 times
# (autorelax resumes from its .traj; dmchain now retries OOM-killed stages up to 7 times per run). Log: ~/work/queue14.log
until grep -q "queue 13 finished" ~/work/queue13.log 2>/dev/null; do sleep 60; done
cd /home/user/DM_target_mats/src; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue14.log; }
for i in 1 2 3 4; do
  grep -q "srsn2as2 retry done\|srsn2as2 rerun.*done" ~/work/queue13.log ~/work/queue14.log 2>/dev/null && break
  log "srsn2as2 rerun $i start"
  if python -m dmchain run ../specs/SrSn2As2_newmaterial.yaml >> ~/work/queue11_srsn2as2.log 2>&1; then log "srsn2as2 rerun $i done"; break; else log "srsn2as2 rerun $i FAILED"; fi
done
log "queue 14 finished"
