#!/bin/bash
# Queue 90 (2026-12-22), after queue 94 (atomic dipole layers): deep neutral acceptors in Si (research/deep_acceptors/README.md).
# PBE 64-atom supercells, level (0/-) by the In-marker method and the optical-thermal shift. Calibration: In Tl B Al Ga; tests with
# measured levels: Zn Cu Au; predictions: Cd Be Hg Mg Ag. Aim: a neutral acceptor near Ev+0.46 eV, which would run at ~70 K.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue90.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO || exit 1
until tail -n1 $DMT_WORK/queue94.log 2>/dev/null | grep -q "queue 94 finished"; do sleep 120; done
# 2026-12-26: 60 Ry is too low for d electrons (Zn, Cd metals off by 0.9 and 2.7 eV/atom), so every element gets its final energies again at 90 Ry
# (--recut 90); Ga, Zn, Cd first (files on disk: shows whether the error cancels), then In (the reference) and the rest.
D=research/deep_acceptors/dft; W=$DMT_WORK/deep_acceptors; mkdir -p $W
has(){ python -c "import json,sys;sys.exit(0 if 'D' in json.load(open('research/deep_acceptors/results/dft_levels.json')).get('$1',{}) and 'ecut90' in json.load(open('research/deep_acceptors/results/dft_levels.json'))['$1'] else 1)" 2>/dev/null; }
for X in Ga Zn Cd In Cu Au Ag Hg Be Mg; do                      # Tl Al B at 90 Ry: moved to the end of queue 91 (all others moved by -37 +- 1 meV)
  has $X && continue
  while m=$(df -m --output=avail $DMT_WORK | tail -n1); [ $m -lt 700 ]; do log "waiting: $m MB free"; sleep 120; done
  log "acceptor $X: relax X0, vertical X-, relax X- (unless done), final energies at 90 Ry"
  nice -n 5 python $D/acceptor_levels.py --el $X --np 4 --recut 90 >> $DMT_WORK/queue90_$X.log 2>&1 \
    && log "acceptor $X done: $(python $D/acceptor_levels.py --summary 2>/dev/null | grep "^| $X |")" || log "acceptor $X FAILED (see queue90_$X.log)"
done
python $D/acceptor_levels.py --summary >> $DMT_WORK/queue90_summary.log 2>&1
log "queue 90 finished"
