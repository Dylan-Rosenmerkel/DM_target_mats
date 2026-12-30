#!/bin/bash
# Queue 33 (2026-11-26): migration fold with the code-collision fix (patch 0007 regenerated): n_e <= 20 migration scans redone; 210Pb PCC
# with back-surface collection floors 1 % / 3 % (pcc_surface_floor.py templates); measured-diffusion acceptance in both modes (EFFMEAS).
# src/analysis/si_migration.py (each output skipped if present). Relaunched by resume_all.sh. Log ~/work/queue33.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue33.log; }
until [ -x $DMT_WORK/ccd_build/src/build/ccdarksens_scan_generic ] && grep -q "if (n > ne_max_mc) continue" $DMT_WORK/ccd_build/src/src/response/NeSpaceResponseFold.cc 2>/dev/null \
      && [ -L $DMT_WORK/ccd_trial/Si_light_rates_shared/rates_dE0.01 ]; do sleep 120; done
[ -f data/pcc/pcc_template_pb210_floor0.01.csv ] || python3 src/analysis/pcc_surface_floor.py >> $DMT_WORK/q33.log 2>&1
for mode in "" "WITH_FLOORS=1" "EFFMEAS=1"; do
  log "si_migration $mode start"
  env $mode nice -n 5 python3 src/analysis/si_migration.py >> $DMT_WORK/q33.log 2>&1 && log "si_migration $mode done" || log "si_migration $mode FAILED (see $DMT_WORK/q33.log)"
done
log "queue 33 finished"
