#!/bin/bash
# Queue 77 (2026-12-14; user: "Calculate these from first principles and make no mistakes."): direct eeh Auger coefficient of
# n-type Si from DFT wavefunctions (research/pcc_firstprinciples/auger/direct_eeh.py), ONE core. First the 18-function Wannier
# bands on a 12^3 grid ($DMT_WORK/pcc_fp/auger/wan12; the 8^3 set is off by up to 50 meV between grid points, too coarse for the
# energy-conservation delta at 135 K). Cases re-targeted the same day: the 3e20 SIMS plateau is the poly, and the Fe-55 collection
# depth is set by Auger at n = 1e19-1e20 (C x0.1 for n in [3e19, 1e20) moves the 10 % point by -0.45 um; for n >= 1e20 by 0.00),
# so the 135 K cases are at 1e19, 3e19, 1e20 (gaps from the many-body band-gap narrowing of cce_models at 135 K: 1.090, 1.068,
# 1.032 eV). Free-carrier screening off by default: the Auger exchange carries ~1 eV, far above the plasma energy, where the
# electron gas does not screen (dynamic Lindhard, scratch dyn_screen.py); one static-screening run bounds it.
#   val300            300 K, 1e18, gap 1.1245: validation against the published direct value (Bushick & Kioupakis 0.86e-31)
#   a135_3e19/1e20/1e19   the densities that set the collection depth
#   nd135             135 K, 1e18, gap 1.159: temperature effect alone
#   a135_3e19_static  static Thomas-Fermi screening bound;  a135_3e19_eg109: gap with the smaller (del Alamo) narrowing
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
log "Wannier 12^3: $(grep 'Omega Total' $W/wan12/si.wout | tail -1 | tr -s ' ')"
# GATE (2026-12-14 04:20 UTC): the 12^3 s/p/d model is exact on its grid but between grid points near Gamma its top valence band
# rises up to 0.12 eV ABOVE the true VBM (DFT check, scratch wan12val), which would put the holes in a spurious bump. The Auger
# runs wait until a band model has passed the off-grid DFT check: $W/bands_validated.ok holds the directory of its hr/wsvec files.
while [ ! -s $W/bands_validated.ok ]; do
  [ -n "$GATED" ] || log "waiting for a validated band model ($W/bands_validated.ok)"; GATED=1
  sleep 300
done
BD=$(head -n1 $W/bands_validated.ok)
log "band model: $BD"
[ -f $W/si/tmp/si.save/charge-density.dat ] || { log "missing SCF in $W/si"; exit 1; }
run(){ tag=$1; shift
  [ -f $R/auger_direct_$tag.json ] && return
  log "auger $tag: $*"
  nice -n 5 python $A/direct_eeh.py "$@" --hr $BD/si_hr.dat --wsvec $BD/si_wsvec.dat --work $W/run_$tag --out $R/auger_direct_$tag.json >> $DMT_WORK/queue77_$tag.log 2>&1 \
    && log "  $tag: $(tail -n1 $DMT_WORK/queue77_$tag.log)" || log "  $tag FAILED (see queue77_$tag.log)"
}
P="--npool 300000 --m 400000 --k 1500"
run val300 --T 300 --n 1e18 --eg 1.1245 $P --bl 0.30 --bt 0.16 --bh 0.30
run a135_3e19 --T 135 --n 3e19 --eg 1.068 --screen none $P --bl 0.28 --bt 0.14 --bh 0.25
run a135_1e20 --T 135 --n 1e20 --eg 1.032 --screen none $P --bl 0.32 --bt 0.16 --bh 0.25
run a135_1e19 --T 135 --n 1e19 --eg 1.090 --screen none $P --bl 0.26 --bt 0.13 --bh 0.25
run nd135  --T 135 --n 1e18 --eg 1.159 $P --bl 0.24 --bt 0.12 --bh 0.25
run a135_3e19_static --T 135 --n 3e19 --eg 1.068 --screen static $P --bl 0.28 --bt 0.14 --bh 0.25
run a135_3e19_eg109 --T 135 --n 3e19 --eg 1.089 --screen none $P --bl 0.28 --bt 0.14 --bh 0.25
log "queue 77 finished"
