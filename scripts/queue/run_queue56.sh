#!/bin/bash
# Queue 56 (2026-11-30): the backside dead stack is ~1.45-1.5 um, not 3.3 um (ToF-SIMS backside profile, docs/ccd_discovery_summary-2/
# figures/tofsims_back.png: outer P-poly / oxide / thin poly / oxide / nitride? / ~0.5-0.6 um gettering poly; poly/Si interface at
# ~1.4-1.6 um; mass thickness ~1.5 um Si-equivalent). User 2026-11-30: rerun the outer-oxide 210Pb/210Bi cases at 1.5 um after Yambo.
# Same settings as queue 45 (Joy tracks, corrected decay scheme, measured 210Bi shape factor) for the h4 and pdiff collection profiles;
# 0.9 and 3.3 um stay as bounds. Waits for queue 55. Single-core python; scans serialized by a lock. Log ~/work/queue56.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue56.log; }
until tail -n1 $DMT_WORK/queue55.log 2>/dev/null | grep -q "queue 55 finished"; do sleep 120; done
scan(){ flock $DMT_WORK/.q56_scan.lock env "$@" nice -n 5 python3 src/analysis/pcc_track_scans.py >> $DMT_WORK/q56.log 2>&1; }
chain(){ ps=$1; export PROFILE_SET=$ps TRACK_MODEL=joy PB_SOURCE=outer T_DEAD_UM=1.5
  [ -f data/pcc/pcc_track_mc_joy_outer_${ps}_dead1.5.json ] || { log "$ps outer tracks start"; NDEC=200000 nice -n 5 python3 src/analysis/pcc_track_mc.py >> $DMT_WORK/q56_$ps.log 2>&1 || { log "$ps outer tracks FAILED"; return 1; }; }
  [ -f data/pcc/pcc_bi210_mc_outer_${ps}_dead1.5.json ] || { log "$ps outer Bi start"; NDEC=100000 nice -n 5 python3 src/analysis/pcc_bi210_mc.py >> $DMT_WORK/q56_$ps.log 2>&1 || { log "$ps outer Bi FAILED"; return 1; }; }
  log "$ps scans"; scan || log "$ps scans pb FAILED"; scan TPL_PREFIX=pbbi || log "$ps scans pbbi FAILED"; log "$ps done"; }
chain h4 & chain pdiff & wait
log "queue 56 finished"
