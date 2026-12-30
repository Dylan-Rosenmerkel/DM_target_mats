#!/bin/bash
# Queue 93 (2026-12-22), between queues 92 and 90: explicit CdS and CdSe contacts on Si(001) with an As or Ga interlayer
# STOPPED 2026-12-22: a full As sheet moves CdS up by ~2.8 eV, the stack has no PBE gap and fixed occupations are not valid; see queue 94.
# (research/interfaces/dft/qe_contact001.py). Questions: does the threshold found through the vacuum level (CdS 0.76 eV, CdSe 0.42 eV)
# survive a real contact, and how far can the interlayer move it? 24 atoms each.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue93.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO || exit 1
until tail -n1 $DMT_WORK/queue92.log 2>/dev/null | grep -q "queue 92 finished"; do sleep 120; done
D=research/interfaces/dft
has(){ python -c "import json,sys;sys.exit(0 if '$1' in json.load(open('research/interfaces/results/contact001.json')) else 1)" 2>/dev/null; }
for J in "CdS As" "CdS Ga" "CdSe As" "CdSe Ga"; do
  set -- $J; has "$1|$2" && continue
  log "contact $1 with $2 layer: bulk, relax, lineup"
  nice -n 5 python $D/qe_contact001.py --X $1 --layer $2 --np 4 >> $DMT_WORK/queue93_$1_$2.log 2>&1 \
    && log "contact $1 $2 done: $(python $D/qe_contact001.py --summary 2>/dev/null | grep "^| $1 | $2 |")" || log "contact $1 $2 FAILED (see queue93_$1_$2.log)"
done
log "queue 93 finished"
