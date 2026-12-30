#!/bin/bash
# Queue 47 (2026-11-27): 210Bi with the measured first-forbidden spectrum shape (audit O3) for the best-estimate cases
# (h4 and pdiff, outer oxide and in Si), then the 210Pb+210Bi limit scans. Old Bi outputs kept as *_allowed.json; cached pbbi scans are
# moved away first (pcc_track_scans.py skips existing scan files). Log ~/work/queue47.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue47.log; }
mkdir -p $DMT_WORK/stale_scans_q47
one(){ ps=$1; src=$2
  export TRACK_MODEL=joy PROFILE_SET=$ps PB_SOURCE=$src BI_SHAPE=measured
  if [ $src = outer ]; then export T_DEAD_UM=3.3; sfx=_outer_${ps}_dead3.3; tag=joy_outer_${ps}_dead3.3; else unset T_DEAD_UM; sfx=_${ps}; tag=joy_${ps}; fi
  f=data/pcc/pcc_bi210_mc${sfx}.json
  [ -f ${f%.json}_allowed.json ] || cp $f ${f%.json}_allowed.json
  if ! grep -q '"shape": "measured"' $f 2>/dev/null; then
    log "$ps $src Bi (measured shape) start"; NDEC=100000 nice -n 5 python3 src/analysis/pcc_bi210_mc.py >> $DMT_WORK/q47.log 2>&1 || { log "$ps $src Bi FAILED"; return 1; }
  fi
  for g in data/benchmarks/integration/cpp_scan_Si_*_pcctrack_pbbi_${tag}_*.json; do [ -f "$g" ] && mv "$g" $DMT_WORK/stale_scans_q47/; done
  log "$ps $src pbbi scans"; TPL_PREFIX=pbbi nice -n 5 python3 src/analysis/pcc_track_scans.py >> $DMT_WORK/q47.log 2>&1 || log "$ps $src pbbi scans FAILED"
}
( one h4 outer; one h4 si ) & ( one pdiff outer; one pdiff si ) & wait
log "queue 47 finished"
