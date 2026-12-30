#!/bin/bash
# Queue 87 (2026-12-20). Explicit beta-FeSi2(100)/Si(001) stack, relaxed, valence-band lineup (qe_fesi2_si.py --stage sl),
# after the bulk references of queue 86. Interface model I = full Si8 interface planes (all Fe 8-fold, 96 atoms).
# 2026-12-21 reorder: model II (88 atoms, diamond-continuing half interface) moved to queue 89, after the superlattice absorption
# of model I (queue 88, the direct test of the interface transition) and the CdSe/CdS type-II checks. The two models bracket the
# interface-structure error; their energy difference minus 8 mu_Si(bulk) says which one a film on Si prefers.
# The relax resumes from its last ionic step after a container restart (no wavefunctions on disk).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue87.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue86.log 2>/dev/null | grep -q "queue 86 finished"; do sleep 120; done
D=research/interfaces/dft; W=$DMT_WORK/interfaces/fesi2_si
[ -f $W/bulk.done ] || { log "bulk references missing (queue 86 failed?): stop"; log "queue 87 finished"; exit 0; }
# a stack-I run started by the previous version of this script can outlive it: wait, then rerun (cheap: finished steps skip)
while pgrep -f "qe_fesi2_si.py --stage sl --model I( |$)" >/dev/null; do sleep 120; done
if [ ! -f $W/stack_I.done ]; then
  log "stack I: relax + final SCF + lineup (60 Ry)"
  nice -n 5 python $D/qe_fesi2_si.py --stage sl --model I --np 4 --nk 2 >> $DMT_WORK/queue87_I.log 2>&1 \
    && touch $W/stack_I.done && log "stack I done: $(tail -n1 $DMT_WORK/queue87_I.log)" \
    || log "stack I FAILED (see queue87_I.log)"
fi
log "queue 87 finished"
