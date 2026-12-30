#!/bin/bash
# Queue 15 (2026-11-04): SrSn2As2 after the primitive-cell + fractional-occupation fixes (queue 14 used up its reruns).
# (autorelax resumes from its .traj; dmchain now retries OOM-killed stages up to 7 times per run). Log: ~/work/queue15.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
until grep -q "queue 14 finished" $DMT_WORK/queue14.log 2>/dev/null; do sleep 60; done
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue15.log; }
for i in 1 2 3 4; do
  grep -q "srsn2as2 rerun.*done" $DMT_WORK/queue15.log 2>/dev/null && break
  log "srsn2as2 rerun $i start"
  if python -m dmchain run ../specs/SrSn2As2_newmaterial.yaml >> $DMT_WORK/queue11_srsn2as2.log 2>&1; then log "srsn2as2 rerun $i done"; break; else log "srsn2as2 rerun $i FAILED"; fi
done
log "queue 15 finished"
