#!/bin/bash
# Queue 34 (2026-11-26, user: "start any new runs that naturally come off of these latest results"): src/analysis/si_followups.py
# (A) Si reference band in migration mode (lewis2025, bulk cascade); (B) back-surface floor 0.3/0.5/2 % (sum rule + migration);
# (C) DAMIC LEE in migration mode. Starts after queue 33. Resumable; relaunched by resume_all.sh. Log ~/work/queue34.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue34.log; }
until [ -x $DMT_WORK/ccd_build/src/build/ccdarksens_scan_generic ] && grep -q "if (n > ne_max_mc) continue" $DMT_WORK/ccd_build/src/src/response/NeSpaceResponseFold.cc 2>/dev/null \
      && [ -L $DMT_WORK/ccd_trial/Si_light_rates_shared/rates_dE0.01 ] && tail -n1 $DMT_WORK/queue33.log | grep -q "queue 33 finished"; do sleep 120; done
log "follow-ups start"
nice -n 5 python3 src/analysis/si_followups.py >> $DMT_WORK/q34.log 2>&1 && log "follow-ups done" || { log "follow-ups FAILED (see $DMT_WORK/q34.log)"; exit 1; }
log "queue 34 finished"
