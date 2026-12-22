#!/bin/bash
# Queue 49 (2026-11-28, user: "keep going on Si and then queue the materials stuff for after"): when the Si work is marked done
# (touch ~/work/si_work_done), un-pause the materials queues 20 (GW SrSn2As2), 22 (ZrTe5 chain) and 25 (5-material yield fit) and launch them.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue49.log; }
until [ -f $DMT_WORK/si_work_done ]; do sleep 120; done
log "Si work done: un-pausing 20 22 25"
sed -i -E '/by the user/!{/^(20|22|25)( |$)/d}' scripts/queue/paused.txt
bash scripts/queue/resume_all.sh >> $DMT_WORK/queue49.log 2>&1
log "queue 49 finished"
