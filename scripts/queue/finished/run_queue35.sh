#!/bin/bash
# Queue 35 (2026-11-26, user: "continue exploring and improving"): target materials in the 2026-11-26 detector model
# (src/analysis/targets_today_model.py: committed cards, default vs migration + measured acceptance, Si lewis2025 reference).
# Resumable (per-scan JSONs in ~/work/targets/results); relaunched by resume_all.sh. Log ~/work/queue35.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue35.log; }
if [ ! -x $DMT_WORK/ccd_build/src/build/ccdarksens_scan_generic ]; then
  [ -x $DMT_OPT/mamba/root/envs/ccd/bin/root-config ] || rm -rf $DMT_OPT/mamba/root/envs/ccd
  log "CCDarkSens rebuild start"; bash scripts/setup_ccdarksens.sh >> $DMT_WORK/q35_setup.log 2>&1 && log "CCDarkSens rebuild done" || { log "rebuild FAILED"; exit 1; }
fi
log "targets start"
nice -n 5 python3 src/analysis/targets_today_model.py >> $DMT_WORK/q35.log 2>&1 && log "targets done" || { log "targets FAILED (see $DMT_WORK/q35.log)"; exit 1; }
log "queue 35 finished"
