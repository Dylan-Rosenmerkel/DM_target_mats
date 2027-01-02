#!/bin/bash
# SrCd2Sb2 8x8x6 production: yield round 3 (Si near-threshold constraint) -> card -> limits. Reports into ~/work/queue6.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
if python -m dmchain run ../specs/SrCd2Sb2_ecut100_k886.yaml > $DMT_WORK/queue6_scs_yield4.log 2>&1; then echo "[$(date -u +%T)] scs_yield4 done" >> $DMT_WORK/queue6.log
else echo "[$(date -u +%T)] scs_yield4 FAILED (see $DMT_WORK/queue6_scs_yield4.log)" >> $DMT_WORK/queue6.log; fi
