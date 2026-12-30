#!/bin/bash
# SrCd2Sb2: yield tables of both cascade models + limits for every variant (yield-model band at low mass); after queue 5b
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
until grep -q "queue 5b finished" $DMT_WORK/queue5.log 2>/dev/null; do sleep 60; done
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
if nice -n 5 python -m dmchain run ../specs/SrCd2Sb2_ecut100.yaml > $DMT_WORK/queue5_scs_yield3.log 2>&1; then echo "[$(date -u +%T)] scs_yield3 done" >> $DMT_WORK/queue5.log
else echo "[$(date -u +%T)] scs_yield3 FAILED (see $DMT_WORK/queue5_scs_yield3.log)" >> $DMT_WORK/queue5.log; fi
