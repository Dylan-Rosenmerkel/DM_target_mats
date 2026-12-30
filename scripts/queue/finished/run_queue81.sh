#!/bin/bash
# Queue 81 CANCELLED (user 2026-12-16: "give up on this lane with queue 81", GaAs is not a useful target). It was the HSE06
# edge shifts for the (110) bridge chain (git history has the old script). Kept as a stub so queue 80, which waits for
# "queue 81 finished", still starts right after queue 79.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
L=$DMT_WORK/queue81.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
until tail -n1 $DMT_WORK/queue79.log 2>/dev/null | grep -q "queue 79 finished"; do sleep 120; done
log "cancelled (user 2026-12-16)"
log "queue 81 finished"
