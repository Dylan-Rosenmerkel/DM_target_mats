#!/bin/bash
# Queue 38 (2026-11-26): where does the 210Pb sit? Joy MC with a 0.9 um dead backside coating: source uniform in the coating, or on its
# outer surface (PB_SOURCE=coating|outer), 2e5 decays each, then the Si limit scans. Log ~/work/queue38.log
export OMP_NUM_THREADS=1; R=/home/user/DM_target_mats; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue38.log; }
for src in coating outer; do
  if [ ! -f data/pcc/pcc_track_mc_joy_${src}.json ]; then
    log "Joy MC $src start"; PB_SOURCE=$src TRACK_MODEL=joy NDEC=200000 nice -n 5 python3 src/analysis/pcc_track_mc.py >> ~/work/q38.log 2>&1 && log "Joy MC $src done" || { log "Joy MC $src FAILED"; exit 1; }
  fi
  log "scans $src start"; PB_SOURCE=$src TRACK_MODEL=joy nice -n 5 python3 src/analysis/pcc_track_scans.py >> ~/work/q38.log 2>&1 && log "scans $src done" || { log "scans $src FAILED"; exit 1; }
done
log "queue 38 finished"
