#!/bin/bash
# Keep-alive watcher for queues 9-11 (the container is reclaimed if nothing runs): returns on a new dmchain stage line, a queue
# done/FAILED/finished line, or a NEW traceback. Run with run_in_background and the max timeout; re-arm when it ends.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
L="$DMT_WORK/queue9_srsn2sb2.log $DMT_WORK/queue10_srcd2as2.log $DMT_WORK/queue11_srsn2as2.log"
Q="$DMT_WORK/queue9.log $DMT_WORK/queue10.log $DMT_WORK/queue11.log $DMT_WORK/queue12.log $DMT_WORK/queue13.log $DMT_WORK/queue14.log"
c(){ cat $L 2>/dev/null | grep -c "dmchain\]"; }; q(){ cat $Q 2>/dev/null | grep -cE "done|FAILED|finished"; }; t(){ cat $L 2>/dev/null | grep -c Traceback; }
$DMT_REPO/scripts/queue/resume_all.sh >/dev/null; sleep 60
a=$(c); b=$(q); tb=$(t)
until [ "$(c)" -gt "$a" ] || [ "$(q)" -gt "$b" ] || [ "$(t)" -gt "$tb" ]; do sleep 60; done
for f in $Q; do tail -n 2 $f 2>/dev/null; done; cat $L 2>/dev/null | grep "dmchain\]\|Traceback" | tail -n 4
