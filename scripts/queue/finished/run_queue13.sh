#!/bin/bash
# Queue 13 (2026-11-01): retry SrSn2As2 after queue 12 (its r2SCAN cell relax was OOM-killed at 10:56; autorelax resumes from the
# saved .traj, and dmchain now retries OOM-killed MPI stages itself). Log: ~/work/queue13.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
until grep -q "queue 12 finished" $DMT_WORK/queue12.log 2>/dev/null; do sleep 60; done
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue13.log; }
log "srsn2as2 retry start"
if python -m dmchain run ../specs/SrSn2As2_newmaterial.yaml >> $DMT_WORK/queue11_srsn2as2.log 2>&1; then log "srsn2as2 retry done"; else log "srsn2as2 retry FAILED"; fi
log "queue 13 finished"
