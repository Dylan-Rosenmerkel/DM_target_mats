#!/bin/bash
# SrCd2Sb2 main result (8x8x6, SOC) with the round-6 yield default (effective-mass carriers): ionization -> card -> limits. Log: ~/work/queue9.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
cp $DMT_WORK/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits.json $DMT_WORK/scs_k886_limits_soc_round4.json
if nice -n 5 python -m dmchain run ../specs/SrCd2Sb2_ecut100_k886.yaml > $DMT_WORK/queue9_scs_yield6.log 2>&1; then echo "[$(date -u +%F' '%T)] scs_yield6 done" >> $DMT_WORK/queue9.log
else echo "[$(date -u +%F' '%T)] scs_yield6 FAILED (see $DMT_WORK/queue9_scs_yield6.log)" >> $DMT_WORK/queue9.log; fi
