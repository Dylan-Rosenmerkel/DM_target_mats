#!/bin/bash
# Queue 45 (2026-11-27): background re-baseline with the 210Pb in the OUTER oxide (radon recoil implantation; DFT: the ring-window
# barrier ~2 eV keeps it there). For the newer collection profiles (h4 = H4 many-body 135/185 K; pdiff = predicted P profiles):
#   outer (3.3 um dead stack): 210Pb Joy tracks, 210Bi MC, limit scans for 210Pb alone and 210Pb+210Bi
#   si (for comparison):       210Bi MC, limit scans for 210Pb+210Bi
# Waits for queue 44 (DFT, 4 cores) to finish first. Log ~/work/queue45.log
R=/home/user/DM_target_mats; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue45.log; }
until tail -n1 ~/work/queue44.log 2>/dev/null | grep -q "queue 44 finished"; do sleep 120; done
for ps in h4 pdiff; do
  export PROFILE_SET=$ps TRACK_MODEL=joy
  # outer oxide
  export PB_SOURCE=outer T_DEAD_UM=3.3
  [ -f data/pcc/pcc_track_mc_joy_outer_${ps}_dead3.3.json ] || { log "$ps outer tracks start"; NDEC=200000 python3 src/analysis/pcc_track_mc.py >> ~/work/q45.log 2>&1 || log "$ps outer tracks FAILED"; }
  [ -f data/pcc/pcc_bi210_mc_outer_${ps}_dead3.3.json ] || { log "$ps outer Bi start"; NDEC=100000 python3 src/analysis/pcc_bi210_mc.py >> ~/work/q45.log 2>&1 || log "$ps outer Bi FAILED"; }
  log "$ps outer scans"; python3 src/analysis/pcc_track_scans.py >> ~/work/q45.log 2>&1 || log "$ps outer scans pb FAILED"
  TPL_PREFIX=pbbi python3 src/analysis/pcc_track_scans.py >> ~/work/q45.log 2>&1 || log "$ps outer scans pbbi FAILED"
  # in the silicon
  export PB_SOURCE=si; unset T_DEAD_UM
  [ -f data/pcc/pcc_bi210_mc_${ps}.json ] || { log "$ps si Bi start"; NDEC=100000 python3 src/analysis/pcc_bi210_mc.py >> ~/work/q45.log 2>&1 || log "$ps si Bi FAILED"; }
  log "$ps si scans"; TPL_PREFIX=pbbi python3 src/analysis/pcc_track_scans.py >> ~/work/q45.log 2>&1 || log "$ps si scans pbbi FAILED"
done
log "queue 45 finished"
