#!/bin/bash
# Queue 35 (2026-11-26, user: "continue exploring and improving"): target materials in the 2026-11-26 detector model
# (src/analysis/targets_today_model.py: committed cards, default vs migration + measured acceptance, Si lewis2025 reference).
# Resumable (per-scan JSONs in ~/work/targets/results); relaunched by resume_all.sh. Log ~/work/queue35.log
export OMP_NUM_THREADS=1; R=/home/user/DM_target_mats; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue35.log; }
if [ ! -x ~/work/ccd_build/src/build/ccdarksens_scan_generic ]; then
  [ -x ~/opt/mamba/root/envs/ccd/bin/root-config ] || rm -rf ~/opt/mamba/root/envs/ccd
  log "CCDarkSens rebuild start"; bash scripts/setup_ccdarksens.sh >> ~/work/q35_setup.log 2>&1 && log "CCDarkSens rebuild done" || { log "rebuild FAILED"; exit 1; }
fi
log "targets start"
nice -n 5 python3 src/analysis/targets_today_model.py >> ~/work/q35.log 2>&1 && log "targets done" || { log "targets FAILED (see ~/work/q35.log)"; exit 1; }
log "queue 35 finished"
