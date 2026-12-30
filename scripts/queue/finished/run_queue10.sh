#!/bin/bash
# Queue 10 (2026-10-29): SrCd2As2 through the full chain as a new material, after queue 9 (SrSn2Sb2). Log: ~/work/queue10.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
until grep -q "queue 9b finished" $DMT_WORK/queue9.log 2>/dev/null; do sleep 60; done
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
echo "[$(date -u +%F' '%T)] srcd2as2 start" >> $DMT_WORK/queue10.log
if python -m dmchain run ../specs/SrCd2As2_newmaterial.yaml > $DMT_WORK/queue10_srcd2as2.log 2>&1; then echo "[$(date -u +%F' '%T)] srcd2as2 done" >> $DMT_WORK/queue10.log
else echo "[$(date -u +%F' '%T)] srcd2as2 FAILED (see $DMT_WORK/queue10_srcd2as2.log)" >> $DMT_WORK/queue10.log; fi
