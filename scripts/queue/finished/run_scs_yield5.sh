#!/bin/bash
# SrCd2Sb2 8x8x6 production with the first-principles yield (round 4, model elf) -> card -> limits (all variants). Log: ~/work/queue7.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
cp $DMT_WORK/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits.json $DMT_WORK/scs_k886_limits_yield3.json
if python -m dmchain run ../specs/SrCd2Sb2_ecut100_k886.yaml > $DMT_WORK/queue7_scs_yield5.log 2>&1; then echo "[$(date -u +%F' '%T)] scs_yield5 done" >> $DMT_WORK/queue7.log
else echo "[$(date -u +%F' '%T)] scs_yield5 FAILED (see $DMT_WORK/queue7_scs_yield5.log)" >> $DMT_WORK/queue7.log; fi
