#!/bin/bash
# Queue 34 (2026-11-26, user: "start any new runs that naturally come off of these latest results"): src/analysis/si_followups.py
# (A) Si reference band in migration mode (lewis2025, bulk cascade); (B) back-surface floor 0.3/0.5/2 % (sum rule + migration);
# (C) DAMIC LEE in migration mode. Starts after queue 33. Resumable; relaunched by resume_all.sh. Log ~/work/queue34.log
export OMP_NUM_THREADS=1; R=/home/user/DM_target_mats; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue34.log; }
until [ -x ~/work/ccd_build/src/build/ccdarksens_scan_generic ] && grep -q "if (n > ne_max_mc) continue" ~/work/ccd_build/src/src/response/NeSpaceResponseFold.cc 2>/dev/null \
      && [ -L ~/work/ccd_trial/Si_light_rates_shared/rates_dE0.01 ] && tail -n1 ~/work/queue33.log | grep -q "queue 33 finished"; do sleep 120; done
log "follow-ups start"
nice -n 5 python3 src/analysis/si_followups.py >> ~/work/q34.log 2>&1 && log "follow-ups done" || { log "follow-ups FAILED (see ~/work/q34.log)"; exit 1; }
log "queue 34 finished"
