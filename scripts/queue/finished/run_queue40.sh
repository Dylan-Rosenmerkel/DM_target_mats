#!/bin/bash
# Queue 40 (2026-11-26): back-contact CCE models H0-H3 and the 3.3 um dead backside stack.
#  A: our H0-H3 solver (data/pcc/cce_models.json)            -> 210Pb Joy track MC (Si source) + Si limit scans
#  B: P. Perez Cobo's H0-H3 + DAMIC-paper curves, digitized (data/pcc/cce_ppc.json, z shifted by the 3.3 um stack) -> same
#  C: 210Pb in / on the dead stack with its true thickness 3.3 um (poly + SiO2 + Si3N4, SIMS; was 0.9) -> MC + scans, then 210Bi
# MC chains run in parallel; CCDarkSens scans are serialized by a lock. Every step skips if its output exists. Log ~/work/queue40.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue40.log; }
scan(){ flock $DMT_WORK/.q40_scan.lock env "$@" nice -n 5 python3 src/analysis/pcc_track_scans.py >> $DMT_WORK/q40.log 2>&1; }
chainA(){ [ -f data/pcc/pcc_track_mc_joy_cce.json ] || { log "A MC start"; TRACK_MODEL=joy PROFILE_SET=cce NDEC=200000 nice -n 5 python3 src/analysis/pcc_track_mc.py >> $DMT_WORK/q40A.log 2>&1 || { log "A MC FAILED"; return 1; }; }
          log "A scans start"; scan TRACK_MODEL=joy PROFILE_SET=cce && log "A done" || log "A scans FAILED"; }
chainB(){ [ -f data/pcc/pcc_track_mc_joy_ppc.json ] || { log "B MC start"; TRACK_MODEL=joy PROFILE_SET=ppc NDEC=200000 nice -n 5 python3 src/analysis/pcc_track_mc.py >> $DMT_WORK/q40B.log 2>&1 || { log "B MC FAILED"; return 1; }; }
          log "B scans start"; scan TRACK_MODEL=joy PROFILE_SET=ppc && log "B done" || log "B scans FAILED"; }
chainC(){ for src in coating outer; do
            [ -f data/pcc/pcc_track_mc_joy_${src}_dead3.3.json ] || { log "C MC $src start"; TRACK_MODEL=joy PB_SOURCE=$src T_DEAD_UM=3.3 NDEC=200000 nice -n 5 python3 src/analysis/pcc_track_mc.py >> $DMT_WORK/q40C.log 2>&1 || { log "C MC $src FAILED"; return 1; }; }
            log "C scans $src start"; scan TRACK_MODEL=joy PB_SOURCE=$src T_DEAD_UM=3.3 || log "C scans $src FAILED"
          done
          for src in coating outer; do
            [ -f data/pcc/pcc_bi210_mc_${src}_dead3.3.json ] || { log "C 210Bi $src start"; PB_SOURCE=$src T_DEAD_UM=3.3 NDEC=100000 nice -n 5 python3 src/analysis/pcc_bi210_mc.py >> $DMT_WORK/q40C.log 2>&1 || { log "C 210Bi $src FAILED"; return 1; }; }
            log "C pbbi scans $src start"; scan TPL_PREFIX=pbbi TRACK_MODEL=joy PB_SOURCE=$src T_DEAD_UM=3.3 || log "C pbbi scans $src FAILED"
          done; log "C done"; }
chainA & chainB & chainC & wait
log "queue 40 finished"
