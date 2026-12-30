#!/bin/bash
# Queue 32 (2026-11-26): consistent n_e-mode acceptance (patch 0006 template rule fixed to CCDarkSens' sum rule; patch 0007 migration
# fold) -> src/analysis/si_migration.py (validation first). Then reruns of the earlier PCC / measured-acceptance results that used the
# old template rule or the n_e >= 6 table rows (their outputs were removed; the scripts skip existing outputs).
# Needs CCDarkSens with patch 0007 (setup_ccdarksens.sh applies it after a reset). Relaunched by resume_all.sh. Log ~/work/queue32.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue32.log; }
until [ -x $DMT_WORK/ccd_build/src/build/ccdarksens_scan_generic ] && grep -q "use_migration" $DMT_WORK/ccd_build/src/src/response/NeSpaceResponseFold.cc 2>/dev/null \
      && [ -L $DMT_WORK/ccd_trial/Si_light_rates_shared/rates_dE0.01 ] && tail -n1 $DMT_WORK/queue30.log | grep -q "queue 30 finished"; do sleep 120; done
if [ ! -f data/pcc/pcc_consistent_ratios.json ]; then
  log "consistent-acceptance scans start"
  nice -n 5 python3 src/analysis/si_migration.py >> $DMT_WORK/q32.log 2>&1 && log "consistent-acceptance done" || { log "si_migration FAILED (see $DMT_WORK/q32.log)"; exit 1; }
fi
log "reruns start"
nice -n 5 python3 src/analysis/si_signal_eff_measured.py >> $DMT_WORK/q32.log 2>&1 && log "measured acceptance rerun done" || log "measured acceptance rerun FAILED"
PCC_W_UM=3.1 nice -n 5 python3 src/analysis/si_pcc_backside_eff.py >> $DMT_WORK/q32.log 2>&1 && log "backside w3.1 rerun done" || log "backside w3.1 rerun FAILED"
nice -n 5 python3 src/analysis/si_pcc_profile.py >> $DMT_WORK/q32.log 2>&1 && log "physics-profile rerun done" || log "physics-profile rerun FAILED"
nice -n 5 python3 src/analysis/rescan_measured_acceptance.py >> $DMT_WORK/q32.log 2>&1 && log "measured-acceptance Si rescan rerun done" || log "rescan rerun FAILED"
if [ ! -f data/pcc/pcc_consistent_ratios_floors.json ]; then
  WITH_FLOORS=1 nice -n 5 python3 src/analysis/si_migration.py >> $DMT_WORK/q32.log 2>&1 && log "surface-floor scans done" || log "surface-floor scans FAILED"
fi
log "queue 32 finished"
