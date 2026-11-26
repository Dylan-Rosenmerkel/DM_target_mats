#!/bin/bash
# Queue 33 (2026-11-26): migration fold with the code-collision fix (patch 0007 regenerated): n_e <= 20 migration scans redone; 210Pb PCC
# with back-surface collection floors 1 % / 3 % (pcc_surface_floor.py templates); measured-diffusion acceptance in both modes (EFFMEAS).
# src/analysis/si_migration.py (each output skipped if present). Relaunched by resume_all.sh. Log ~/work/queue33.log
export OMP_NUM_THREADS=1; R=/home/user/DM_target_mats; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue33.log; }
until [ -x ~/work/ccd_build/src/build/ccdarksens_scan_generic ] && grep -q "if (n > ne_max_mc) continue" ~/work/ccd_build/src/src/response/NeSpaceResponseFold.cc 2>/dev/null \
      && [ -L ~/work/ccd_trial/Si_light_rates_shared/rates_dE0.01 ]; do sleep 120; done
[ -f data/pcc/pcc_template_pb210_floor0.01.csv ] || python3 src/analysis/pcc_surface_floor.py >> ~/work/q33.log 2>&1
for mode in "" "WITH_FLOORS=1" "EFFMEAS=1"; do
  log "si_migration $mode start"
  env $mode nice -n 5 python3 src/analysis/si_migration.py >> ~/work/q33.log 2>&1 && log "si_migration $mode done" || log "si_migration $mode FAILED (see ~/work/q33.log)"
done
log "queue 33 finished"
