#!/bin/bash
# Queue 41 (2026-11-26): first-principles follow-ups. Starts after queue 40. Log ~/work/queue41.log
#  A: 210Pb tracks with the H4 back-contact model (Fermi-Dirac + many-body BGN, calibrated to Fe-55), Joy transport, Si source; scans
#  B: 210Pb tracks with the DFT-ELF discrete-loss transport (dmtargets.elf_electron_mc), std profiles, Si source and the outer surface
#     of the 3.3 um dead stack (where recoil implantation puts plated-out 210Pb); scans
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue41.log; }
until tail -n1 $DMT_WORK/queue40.log 2>/dev/null | grep -q "queue 40 finished"; do sleep 120; done
scan(){ flock $DMT_WORK/.q41_scan.lock env "$@" nice -n 5 python3 src/analysis/pcc_track_scans.py >> $DMT_WORK/q41.log 2>&1; }
chainA(){ [ -f data/pcc/pcc_track_mc_joy_h4.json ] || { log "A MC start"; TRACK_MODEL=joy PROFILE_SET=h4 NDEC=200000 nice -n 5 python3 src/analysis/pcc_track_mc.py >> $DMT_WORK/q41A.log 2>&1 || { log "A MC FAILED"; return 1; }; }
          log "A scans start"; scan TRACK_MODEL=joy PROFILE_SET=h4 && log "A done" || log "A scans FAILED"; }
chainB(){ [ -f data/pcc/pcc_track_mc_elf.json ] || { log "B MC si start"; TRACK_MODEL=elf NDEC=200000 nice -n 5 python3 src/analysis/pcc_track_mc.py >> $DMT_WORK/q41B.log 2>&1 || { log "B MC si FAILED"; return 1; }; }
          log "B scans si start"; scan TRACK_MODEL=elf || log "B scans si FAILED"; log "B si done"; }
chainC(){ [ -f data/pcc/pcc_track_mc_elf_outer_dead3.3.json ] || { log "C MC outer start"; TRACK_MODEL=elf PB_SOURCE=outer T_DEAD_UM=3.3 NDEC=200000 nice -n 5 python3 src/analysis/pcc_track_mc.py >> $DMT_WORK/q41C.log 2>&1 || { log "C MC FAILED"; return 1; }; }
          log "C scans start"; scan TRACK_MODEL=elf PB_SOURCE=outer T_DEAD_UM=3.3 && log "C done" || log "C scans FAILED"; }
chainA & chainB & chainC & wait
log "queue 41 finished"
