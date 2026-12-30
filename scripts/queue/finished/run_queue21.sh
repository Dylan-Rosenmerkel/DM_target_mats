#!/bin/bash
# Queue 21 (2026-11-25): CCDarkSens patch 0003 (material-dependent transport) validation, at low priority beside the GW (queue 20).
#   0. rebuild CCDarkSens with patches 0001-0003 if the build is missing (fresh container)
#   1. src/analysis/transport_ccd_check.py: Si regression (no collection length = 2026-11-17 benchmark) + L = 300/100/30 um
# Steps skip finished work; relaunched by scripts/queue/resume_all.sh. Log: ~/work/queue21.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue21.log; }
if [ ! -x $DMT_WORK/ccd_build/src/build/ccdarksens_scan_generic ] || ! grep -q collection_length_um $DMT_WORK/ccd_build/src/src/response/ChargeTransport.cc 2>/dev/null; then
  log "rebuilding CCDarkSens (patches 0001-0003)"
  nice -n 15 bash scripts/setup_ccdarksens.sh >> $DMT_WORK/queue21.log 2>&1 || { log "CCDarkSens build FAILED"; log "queue 21 finished"; exit 1; }
fi
log "transport check start"
nice -n 15 python src/analysis/transport_ccd_check.py >> $DMT_WORK/queue21_check.log 2>&1 \
  && log "transport check done: $(grep 'UL / benchmark' $DMT_WORK/queue21_check.log | tail -6 | tr '\n' ' ')" || log "transport check FAILED (see $DMT_WORK/queue21_check.log)"
log "queue 21 finished"
