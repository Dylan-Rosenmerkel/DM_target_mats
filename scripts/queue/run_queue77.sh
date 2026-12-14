#!/bin/bash
# Queue 77 (2026-12-14; user: "Calculate these from first principles and make no mistakes."): direct eeh Auger coefficient of
# n-type Si from DFT wavefunctions (research/pcc_firstprinciples/auger/direct_eeh.py), ONE core, alongside queue 76 (which
# runs on 3 cores for this reason). First the 18-function Wannier bands on a 12^3 grid ($DMT_WORK/pcc_fp/auger/wan12; the 8^3
# set is off by up to 50 meV between grid points, too coarse for the energy-conservation delta at 135 K), then:
#   val300   300 K, 1e18, gap 1.1245: validation against the published direct value (Bushick & Kioupakis 0.86e-31)
#   nd135    135 K, 1e18, gap 1.159: temperature effect alone
#   d135     135 K, 3e20 (degenerate), gap 1.159 - 0.15 (BGN), static free-carrier screening; and without screening
#   d135_eg  gap 0.98 and 1.05 (BGN range 0.11-0.18 eV of the models in cce_models)
#   d135_1e20, d300_3e20: density and temperature dependence of the degenerate case
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue77.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
A=research/pcc_firstprinciples/auger
R=research/pcc_firstprinciples/results
W=$DMT_WORK/pcc_fp/auger
mkdir -p $R
busy(){ for p in /proc/[0-9]*; do [ "$(readlink $p/cwd 2>/dev/null)" = "$W/wan12" ] && return 0; done; return 1; }
if ! grep -q DONE $W/wan12/run.log 2>/dev/null; then
  if busy; then        # a run started by hand (2026-12-14 03:01 UTC) is still going: wait for it, do not start a second one
    log "waiting for the 12^3 Wannierization already running in $W/wan12"
    while busy && ! grep -q DONE $W/wan12/run.log 2>/dev/null; do sleep 120; done
  fi
  if ! grep -q DONE $W/wan12/run.log 2>/dev/null; then
    log "12^3 Wannierization"
    (cd $W/wan12 && nice -n 10 ./run.sh > run.log 2>&1) || { log "Wannierization FAILED"; exit 1; }
  fi
fi
log "Wannier 12^3: $(grep -A2 'Final State' $W/wan12/si.wout | tail -1 | tr -s ' ')"
[ -f $W/si/tmp/si.save/charge-density.dat ] || { log "missing SCF in $W/si"; exit 1; }
run(){ tag=$1; shift
  [ -f $R/auger_direct_$tag.json ] && return
  log "auger $tag: $*"
  nice -n 5 python $A/direct_eeh.py "$@" --work $W/run_$tag --out $R/auger_direct_$tag.json >> $DMT_WORK/queue77_$tag.log 2>&1 \
    && log "  $tag: $(tail -n1 $DMT_WORK/queue77_$tag.log)" || log "  $tag FAILED (see queue77_$tag.log)"
}
P="--npool 300000 --m 400000 --k 1500"
run val300 --T 300 --n 1e18 --eg 1.1245 $P --bl 0.30 --bt 0.16 --bh 0.30
run d135   --T 135 --n 3e20 --eg 1.009 --screen static $P --bl 0.36 --bt 0.18 --bh 0.25
run nd135  --T 135 --n 1e18 --eg 1.159 $P --bl 0.24 --bt 0.12 --bh 0.25
run d135_noscr --T 135 --n 3e20 --eg 1.009 --screen none $P --bl 0.36 --bt 0.18 --bh 0.25
run d135_eg098 --T 135 --n 3e20 --eg 0.981 --screen static $P --bl 0.36 --bt 0.18 --bh 0.25
run d135_eg105 --T 135 --n 3e20 --eg 1.046 --screen static $P --bl 0.36 --bt 0.18 --bh 0.25
run d135_1e20  --T 135 --n 1e20 --eg 1.032 --screen static $P --bl 0.32 --bt 0.16 --bh 0.25
run d300_3e20  --T 300 --n 3e20 --eg 0.95 --screen static $P --bl 0.40 --bt 0.21 --bh 0.30
log "queue 77 finished"
