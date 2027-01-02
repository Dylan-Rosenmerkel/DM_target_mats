#!/bin/bash
# Queue 37 (2026-11-26): 210Pb PCC with realistic electron transport (Joy single-scattering MC, dmtargets.electron_mc; Si backscatter
# 0.17 validated): track MC (2e5 decays, TRACK_MODEL=joy) then Si limit scans with those templates. Log ~/work/queue37.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue37.log; }
if [ ! -f data/pcc/pcc_track_mc_joy.json ]; then
  log "Joy track MC start"; TRACK_MODEL=joy NDEC=200000 nice -n 5 python3 src/analysis/pcc_track_mc.py >> $DMT_WORK/q37.log 2>&1 && log "Joy track MC done" || { log "Joy track MC FAILED"; exit 1; }
fi
log "Joy track scans start"; TRACK_MODEL=joy nice -n 5 python3 src/analysis/pcc_track_scans.py >> $DMT_WORK/q37.log 2>&1 && log "Joy track scans done" || { log "Joy track scans FAILED"; exit 1; }
log "queue 37 finished"
