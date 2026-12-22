#!/bin/bash
# Queue 94 (2026-12-22), before queue 90: atomic dipole layers at Si(001) interfaces (research/interfaces/dft/qe_dipole001.py). Neighbouring
# acceptor and donor planes shift the film's bands by up to ~1 eV over 0.14 nm. Question: can they bring the valence band of an absorber that
# sits too high (Ge here; InSb, FeSi2 later) level with silicon's? Si on both sides measures the dipole itself. 48 atoms each.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue94.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO || exit 1
D=research/interfaces/dft; W=$DMT_WORK/interfaces/dipole001; mkdir -p $W
has(){ python -c "import json,sys;sys.exit(0 if '$1' in json.load(open('research/interfaces/results/dipole001.json')) else 1)" 2>/dev/null; }
for J in "Si Al P 1" "Ge Al P 1" "Ge Al P 0" "Si Ga As 1" "Ge Ga As 1" "Si Al P 2" "Ge Al P 2"; do
  set -- $J; T=$1_$2$3$4_pn; [ $4 = 0 ] && T=$1
  has $T || [ -f $W/$T.nogap ] && continue
  log "$T: gap check, relax, line-up"
  nice -n 5 python $D/qe_dipole001.py --X $1 --p $2 --n $3 --cov $4 --np 4 >> $DMT_WORK/queue94_$T.log 2>&1; rc=$?
  if [ $rc = 0 ]; then log "$T done: $(tail -n1 $DMT_WORK/queue94_$T.log)"; elif [ $rc = 3 ]; then touch $W/$T.nogap; log "$T skipped: no PBE gap"; else log "$T FAILED (see queue94_$T.log)"; fi
done
log "queue 94 finished"
