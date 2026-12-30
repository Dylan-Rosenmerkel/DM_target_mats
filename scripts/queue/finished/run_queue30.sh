#!/bin/bash
# Queue 30 (2026-11-25, user: "put as many runs as you can to queue ... until 6:50 PM EST"): limits with the measured-diffusion
# acceptance (src/analysis/rescan_measured_acceptance.py: Si lewis2025 + all targets + sigma-grid kink check + better-than-Si).
# Rebuilds CCDarkSens if a container reset removed it; regenerates the Si baselines (rebuild check) and the acceptance tables
# (si_signal_eff_measured.py); targets whose chain workspace is gone are skipped. Resumable; relaunched by resume_all.sh. Log ~/work/queue30.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue30.log; }
# after a container reset: rebuild CCDarkSens + the ROOT env (scripts/setup_ccdarksens.sh); a half-created env (no root-config) is removed first
if [ ! -x $DMT_WORK/ccd_build/src/build/ccdarksens_scan_generic ]; then
  [ -x $DMT_OPT/mamba/root/envs/ccd/bin/root-config ] || rm -rf $DMT_OPT/mamba/root/envs/ccd
  log "CCDarkSens rebuild start"
  bash scripts/setup_ccdarksens.sh >> $DMT_WORK/q30_setup.log 2>&1 && log "CCDarkSens rebuild done" || { log "CCDarkSens rebuild FAILED (see $DMT_WORK/q30_setup.log)"; exit 1; }
fi
if [ ! -f data/pcc/eff_signal_measured_ne20.csv ] && ! pgrep -f si_signal_eff_measured.py >/dev/null; then
  log "acceptance tables missing: running si_signal_eff_measured.py"
  python3 src/analysis/si_signal_eff_measured.py >> $DMT_WORK/q30.log 2>&1 || { log "si_signal_eff_measured FAILED"; exit 1; }
fi
until [ -f data/pcc/eff_signal_measured_ne20.csv ]; do sleep 60; done
log "rescan start"
nice -n 5 python3 src/analysis/rescan_measured_acceptance.py >> $DMT_WORK/q30.log 2>&1 && log "rescan done" || { log "rescan FAILED (see $DMT_WORK/q30.log)"; exit 1; }
log "queue 30 finished"
