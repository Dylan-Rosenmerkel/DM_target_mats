#!/bin/bash
# Queue 30 (2026-11-25, user: "put as many runs as you can to queue ... until 6:50 PM EST"): limits with the measured-diffusion
# acceptance (src/analysis/rescan_measured_acceptance.py: Si lewis2025 + all targets + sigma-grid kink check + better-than-Si).
# Rebuilds CCDarkSens if a container reset removed it; regenerates the Si baselines (rebuild check) and the acceptance tables
# (si_signal_eff_measured.py); targets whose chain workspace is gone are skipped. Resumable; relaunched by resume_all.sh. Log ~/work/queue30.log
export OMP_NUM_THREADS=1; R=/home/user/DM_target_mats; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue30.log; }
# after a container reset: rebuild CCDarkSens + the ROOT env (scripts/setup_ccdarksens.sh); a half-created env (no root-config) is removed first
if [ ! -x ~/work/ccd_build/src/build/ccdarksens_scan_generic ]; then
  [ -x ~/opt/mamba/root/envs/ccd/bin/root-config ] || rm -rf ~/opt/mamba/root/envs/ccd
  log "CCDarkSens rebuild start"
  bash scripts/setup_ccdarksens.sh >> ~/work/q30_setup.log 2>&1 && log "CCDarkSens rebuild done" || { log "CCDarkSens rebuild FAILED (see ~/work/q30_setup.log)"; exit 1; }
fi
if [ ! -f data/pcc/eff_signal_measured_ne20.csv ] && ! pgrep -f si_signal_eff_measured.py >/dev/null; then
  log "acceptance tables missing: running si_signal_eff_measured.py"
  python3 src/analysis/si_signal_eff_measured.py >> ~/work/q30.log 2>&1 || { log "si_signal_eff_measured FAILED"; exit 1; }
fi
until [ -f data/pcc/eff_signal_measured_ne20.csv ]; do sleep 60; done
log "rescan start"
nice -n 5 python3 src/analysis/rescan_measured_acceptance.py >> ~/work/q30.log 2>&1 && log "rescan done" || { log "rescan FAILED (see ~/work/q30.log)"; exit 1; }
log "queue 30 finished"
