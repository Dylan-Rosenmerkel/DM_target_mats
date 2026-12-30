#!/bin/bash
# Queue 95 (2026-12-26), after queue 90: how much of each deep acceptor silicon can hold (research/deep_acceptors/dft/solubility.py).
# Elemental solids (minutes), then neutral interstitials of the candidates near Ev+0.3-0.6 eV (65 atoms, ~40 min each).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue95.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO || exit 1
until tail -n1 $DMT_WORK/queue90.log 2>/dev/null | grep -q "queue 90 finished"; do sleep 120; done
P="nice -n 5 python research/deep_acceptors/dft/solubility.py --np 4"
log "Si64 and elemental solids at 90 Ry"
$P --metals >> $DMT_WORK/queue95_metals.log 2>&1 && log "metals done" || log "metals FAILED (see queue95_metals.log)"
for X in In Cd Zn Cu Au Hg Ag Be Mg; do
  python -c "import json,sys;sys.exit(0 if 'int_$X' in json.load(open('research/deep_acceptors/results/solubility.json')) else 1)" 2>/dev/null && continue
  log "interstitial $X"
  $P --interstitial $X >> $DMT_WORK/queue95_$X.log 2>&1 && log "interstitial $X done" || log "interstitial $X FAILED (see queue95_$X.log)"
done
$P --summary >> $DMT_WORK/queue95_summary.log 2>&1 && log "summary written" || log "summary FAILED (see queue95_summary.log)"
log "queue 95 finished"
