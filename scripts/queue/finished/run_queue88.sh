#!/bin/bash
# Queue 88 (2026-12-20, user: "Add SL absorption"). The FeSi2/Si stack cells of queue 87 are periodic along z, i.e. FeSi2/Si
# superlattices (period ~2.6 nm). qe_fesi2_si.py --stage abs: nscf (3x3x1, no symmetry) + epsilon.x (independent-particle
# eps2) + projwfc.x (layer-resolved DOS) per model, and the same eps2 for bulk strained FeSi2; the excess below FeSi2's own
# onset is the across-the-interface (Si valence band -> FeSi2 conduction band) absorption. Wavefunctions deleted afterwards.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue88.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue87.log 2>/dev/null | grep -q "queue 87 finished"; do sleep 120; done
D=research/interfaces/dft; W=$DMT_WORK/interfaces/fesi2_si
for M in I II; do
  [ -f $W/abs_$M.done ] && continue
  [ -f $W/stack_$M.done ] || { log "stack $M missing: skip"; continue; }
  log "superlattice $M: nscf + eps2 + layer DOS"
  nice -n 5 python $D/qe_fesi2_si.py --stage abs --model $M --np 4 --nk 2 >> $DMT_WORK/queue88_$M.log 2>&1 \
    && touch $W/abs_$M.done && log "superlattice $M done: $(tail -n1 $DMT_WORK/queue88_$M.log)" \
    || log "superlattice $M FAILED (see queue88_$M.log)"
done
log "queue 88 finished"
