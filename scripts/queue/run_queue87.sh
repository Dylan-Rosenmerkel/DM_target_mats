#!/bin/bash
# Queue 87 (2026-12-20). Explicit beta-FeSi2(100)/Si(001) stack, relaxed, valence-band lineup (qe_fesi2_si.py --stage sl),
# after the bulk references of queue 86. Two interface models (README): I = full Si8 interface planes (all Fe 8-fold, 96 atoms),
# II = the diamond-continuing half only (interface Fe 6-fold, every Si 4-fold, 88 atoms); their energy difference minus
# 8 mu_Si(bulk) says which one a film on a Si substrate prefers, and the two lineups bracket the interface-structure error.
# Each relax resumes from its last ionic step after a container restart (no wavefunctions on disk).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue87.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue86.log 2>/dev/null | grep -q "queue 86 finished"; do sleep 120; done
D=research/interfaces/dft; W=$DMT_WORK/interfaces/fesi2_si
[ -f $W/bulk.done ] || { log "bulk references missing (queue 86 failed?): stop"; log "queue 87 finished"; exit 0; }
for M in I II; do
  [ -f $W/stack_$M.done ] && continue
  log "stack $M: relax + final SCF + lineup (60 Ry)"
  nice -n 5 python $D/qe_fesi2_si.py --stage sl --model $M --np 4 --nk 2 >> $DMT_WORK/queue87_$M.log 2>&1 \
    && touch $W/stack_$M.done && log "stack $M done: $(tail -n1 $DMT_WORK/queue87_$M.log)" \
    || { log "stack $M FAILED (see queue87_$M.log)"; break; }
done
log "queue 87 finished"
