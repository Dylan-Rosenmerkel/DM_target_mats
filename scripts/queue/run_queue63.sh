#!/bin/bash
# Queue 63 (2026-12-02, user: "pause ZrTe5 and start the yield work now"): first-principles hot-carrier electron-phonon rates of Si
# (QE + DFPT + EPW self-energy) for the charge-yield cascade, step B3 of docs/theory/near_gap_plan_2026-12-02.md.
# dft/Si_epw/run_si_epw_hot.sh (resumable; reuses the queue-62 DFPT). Log: $DMT_WORK/queue63.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue63.log; }
log "Si hot-carrier EPW start"
nice -n 5 bash $DMT_REPO/dft/Si_epw/run_si_epw_hot.sh 2 >> $DMT_WORK/queue63.log 2>&1 && log "Si hot EPW done" || log "Si hot EPW FAILED (see $DMT_WORK/epw/Si_hot/*.out)"
log "queue 63 finished"
