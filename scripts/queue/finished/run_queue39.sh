#!/bin/bash
# Queue 39 (2026-11-26): the 210Pb daughter 210Bi (beta, Q 1.16 MeV, same activity) as a second back-surface PCC source, for the three
# source locations (si, coating, outer); combined 210Pb + 210Bi templates and Si limit scans. Starts after queue 38. Log ~/work/queue39.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue39.log; }
until tail -n1 $DMT_WORK/queue38.log 2>/dev/null | grep -q "queue 38 finished"; do sleep 120; done
for src in si coating outer; do
  sfx=$([ $src = si ] && echo "" || echo "_$src")
  if [ ! -f data/pcc/pcc_bi210_mc${sfx}.json ]; then
    log "210Bi MC $src start"; PB_SOURCE=$src NDEC=100000 nice -n 5 python3 src/analysis/pcc_bi210_mc.py >> $DMT_WORK/q39.log 2>&1 && log "210Bi MC $src done" || { log "210Bi MC $src FAILED"; exit 1; }
  fi
  log "scans $src start"; TPL_PREFIX=pbbi PB_SOURCE=$src TRACK_MODEL=joy nice -n 5 python3 src/analysis/pcc_track_scans.py >> $DMT_WORK/q39.log 2>&1 && log "scans $src done" || { log "scans $src FAILED"; exit 1; }
done
log "queue 39 finished"
