#!/bin/bash
# Queue 86 (2026-12-20). Explicit beta-FeSi2(100)/Si(001) valence-band offset (research/interfaces/dft/qe_fesi2_si.py).
# Queue 84 left beta-FeSi2 as the best epitaxial candidate (Ev 0.30 eV below Si, Ec - Ev(Si) ~ 0.55 eV with the 0.85 eV gap).
# Stage 1: bulk references at 60 Ry: Si (rotated 16-atom cell), FeSi2 PBE equilibrium (vc-relax) and FeSi2 strained to the
#          Si(001) 2x2 <110> period (vc-relax of the a axis). Stage 2 (the relaxed stack) is added once stage 1 is in.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue86.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue85.log 2>/dev/null | grep -q "queue 85 finished"; do sleep 120; done
D=research/interfaces/dft
if [ ! -f $DMT_WORK/interfaces/fesi2_si/bulk.done ]; then
  log "stage 1: bulk references (Si, FeSi2 eq, FeSi2 strained to Si(001)), 60 Ry"
  nice -n 5 python $D/qe_fesi2_si.py --stage bulk --np 4 >> $DMT_WORK/queue86_bulk.log 2>&1 \
    && touch $DMT_WORK/interfaces/fesi2_si/bulk.done && log "stage 1 done" || log "stage 1 FAILED (see queue86_bulk.log)"
fi
log "queue 86 finished"
