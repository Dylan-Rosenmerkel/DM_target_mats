#!/bin/bash
# Queue 12 (2026-11-01): retry SrCd2As2 after queue 11 (its r2SCAN relax was OOM-killed at 02:28 while a test job ran alongside;
# autorelax resumes from the saved .traj). Log: ~/work/queue12.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
until grep -q "queue 11 finished" $DMT_WORK/queue11.log 2>/dev/null; do sleep 60; done
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue12.log; }
log "srcd2as2 retry start"
if python -m dmchain run ../specs/SrCd2As2_newmaterial.yaml >> $DMT_WORK/queue10_srcd2as2.log 2>&1; then log "srcd2as2 retry done"; else log "srcd2as2 retry FAILED"; fi
log "queue 12 finished"
