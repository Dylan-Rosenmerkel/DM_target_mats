#!/bin/bash
# Queue 42 (2026-11-26): A: 210Pb tracks (Joy) with the P-diffusion collection profiles (PROFILE_SET=pdiff) + scans;
#                        B: DFT Pb migration barriers (dft/pb_migration/pb_barriers.py: si_int, quartz, si_subv). Log ~/work/queue42.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue42.log; }
chainA(){ [ -f data/pcc/pcc_track_mc_joy_pdiff.json ] || { log "A MC start"; TRACK_MODEL=joy PROFILE_SET=pdiff NDEC=200000 nice -n 5 python3 src/analysis/pcc_track_mc.py >> $DMT_WORK/q42A.log 2>&1 || { log "A MC FAILED"; return 1; }; }
          log "A scans start"; TRACK_MODEL=joy PROFILE_SET=pdiff nice -n 5 python3 src/analysis/pcc_track_scans.py >> $DMT_WORK/q42A.log 2>&1 && log "A done" || log "A scans FAILED"; }
chainB(){ for p in si_int si_subv quartz; do
            python3 -c "import json,sys; d=json.load(open('data/benchmarks/pb_migration.json')); sys.exit(0 if '$p' in d['paths'] else 1)" 2>/dev/null && continue
            log "B $p start"
            mpiexec --allow-run-as-root -x OMP_NUM_THREADS=1 -x OPENBLAS_NUM_THREADS=1 -n 3 gpaw python dft/pb_migration/pb_barriers.py $p >> $DMT_WORK/q42B.log 2>&1 && log "B $p done" || log "B $p FAILED"
          done; }
chainA & chainB & wait
log "queue 42 finished"
