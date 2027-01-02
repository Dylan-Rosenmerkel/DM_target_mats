#!/bin/bash
# Queue 62 (2026-12-02, user: "go ahead with the near gap work in that order"): Si phonon-assisted absorption from first principles
# (QE + DFPT + EPW lindabs), validation step A1 of docs/theory/near_gap_plan_2026-12-02.md. Waits for epw.x (built from the QE tree:
# make epw), then dft/Si_epw/run_si_epw.sh (resumable). Log: $DMT_WORK/queue62.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue62.log; }
until [ -x "$QE_BIN/epw.x" ]; do sleep 120; done
log "Si EPW start"
nice -n 5 bash $DMT_REPO/dft/Si_epw/run_si_epw.sh 2 >> $DMT_WORK/queue62.log 2>&1 && log "Si EPW done" || log "Si EPW FAILED (see $DMT_WORK/epw/Si/*.out)"
log "queue 62 finished"
