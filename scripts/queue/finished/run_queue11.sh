#!/bin/bash
# Queue 11 (rewritten 2026-11-01 15:40): SrSn2Sb2 full rerun (response fix for SOC-only gaps; response on 2 ranks after an OOM).
# The SrSn2As2 run that queue 11 started was OOM-killed and moved to queue 13. Queue 12 (SrCd2As2) waits for "queue 11 finished".
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue11.log; }
log "srsn2sb2 full rerun start (response on 2 ranks)"
if python -m dmchain run ../specs/SrSn2Sb2_newmaterial.yaml >> $DMT_WORK/queue9_srsn2sb2.log 2>&1; then log "srsn2sb2 rerun done"; else log "srsn2sb2 rerun FAILED"; fi
log "queue 11 finished"
