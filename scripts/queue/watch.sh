#!/bin/bash
# Keep-alive watcher for queues 9-11 (the container is reclaimed if nothing runs): returns on a new dmchain stage line, a queue
# done/FAILED/finished line, or a NEW traceback. Run with run_in_background and the max timeout; re-arm when it ends.
L="$HOME/work/queue9_srsn2sb2.log $HOME/work/queue10_srcd2as2.log $HOME/work/queue11_srsn2as2.log"
Q="$HOME/work/queue9.log $HOME/work/queue10.log $HOME/work/queue11.log $HOME/work/queue12.log $HOME/work/queue13.log $HOME/work/queue14.log"
c(){ cat $L 2>/dev/null | grep -c "dmchain\]"; }; q(){ cat $Q 2>/dev/null | grep -cE "done|FAILED|finished"; }; t(){ cat $L 2>/dev/null | grep -c Traceback; }
/home/user/DM_target_mats/scripts/queue/resume_all.sh >/dev/null; sleep 60
a=$(c); b=$(q); tb=$(t)
until [ "$(c)" -gt "$a" ] || [ "$(q)" -gt "$b" ] || [ "$(t)" -gt "$tb" ]; do sleep 60; done
for f in $Q; do tail -n 2 $f 2>/dev/null; done; cat $L 2>/dev/null | grep "dmchain\]\|Traceback" | tail -n 4
