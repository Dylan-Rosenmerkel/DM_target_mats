#!/bin/bash
# Queue 92 (2026-12-22), between queues 89 and 90: SiGe layers in Si(001) as internal-photoemission absorbers on the back of a standard
# p-channel CCD (research/interfaces/scripts/effective_qe.py). PBE hole barrier phi against Ge content and thickness: it sets both the
# threshold and the operating temperature. ~28-40 atoms each.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue92.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO || exit 1
until tail -n1 $DMT_WORK/queue89.log 2>/dev/null | grep -q "queue 89 finished"; do sleep 120; done
D=research/interfaces/dft
has(){ python -c "import json,sys;sys.exit(0 if '$1' in json.load(open('research/interfaces/results/sige_well.json')) else 1)" 2>/dev/null; }
for X in Ge4 S8 Ge2 Ge1 Ge8; do   # S16 moved to the end of queue 91: thick wells cannot beat the limits
  has $X && continue
  log "well $X: relax, lineup, top hole state"
  nice -n 5 python $D/sige_well.py --well $X --np 4 >> $DMT_WORK/queue92_$X.log 2>&1 \
    && log "well $X done: $(python $D/sige_well.py --summary 2>/dev/null | grep "^| $X |")" || log "well $X FAILED (see queue92_$X.log)"
done
log "queue 92 finished"
