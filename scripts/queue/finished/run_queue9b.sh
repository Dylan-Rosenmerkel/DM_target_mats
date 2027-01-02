#!/bin/bash
# Queue 9b (2026-10-31): rerun SrSn2Sb2 after the OOM kill of the r2SCAN-D4 relax (fresh process, fmax 0.0065); queue 10 waits for this.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue9.log; }
log "srsn2sb2 (9b) start"
if python -m dmchain run ../specs/SrSn2Sb2_newmaterial.yaml >> $DMT_WORK/queue9_srsn2sb2.log 2>&1; then log "srsn2sb2 (9b) done"; else log "srsn2sb2 (9b) FAILED"; fi
log "queue 9b finished"
