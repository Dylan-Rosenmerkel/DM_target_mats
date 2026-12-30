#!/bin/bash
# Queue 36 (2026-11-26): 210Pb PCC with electron TRACKS (src/analysis/pcc_track_mc.py, 4e5 decays) then the Si limit scans with the track
# templates (pcc_track_scans.py). Resumable; relaunched by resume_all.sh. Log ~/work/queue36.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue36.log; }
if [ ! -f data/pcc/pcc_track_mc.json ] || [ "$(python3 -c "import json;print(json.load(open('data/pcc/pcc_track_mc.json'))['n_decays'])")" -lt 400000 ]; then
  log "track MC start"; NDEC=400000 nice -n 5 python3 src/analysis/pcc_track_mc.py >> $DMT_WORK/q36.log 2>&1 && log "track MC done" || { log "track MC FAILED"; exit 1; }
fi
until [ -x $DMT_WORK/ccd_build/src/build/ccdarksens_scan_generic ] && [ -L $DMT_WORK/ccd_trial/Si_light_rates_shared/rates_dE0.01 ]; do sleep 120; done
log "track scans start"; nice -n 5 python3 src/analysis/pcc_track_scans.py >> $DMT_WORK/q36.log 2>&1 && log "track scans done" || { log "track scans FAILED"; exit 1; }
log "queue 36 finished"
