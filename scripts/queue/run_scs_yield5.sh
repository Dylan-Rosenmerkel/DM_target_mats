#!/bin/bash
# SrCd2Sb2 8x8x6 production with the first-principles yield (round 4, model elf) -> card -> limits (all variants). Log: ~/work/queue7.log
cd /home/user/DM_target_mats/src; export OMP_NUM_THREADS=1
cp ~/work/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits.json ~/work/scs_k886_limits_yield3.json
if python -m dmchain run ../specs/SrCd2Sb2_ecut100_k886.yaml > ~/work/queue7_scs_yield5.log 2>&1; then echo "[$(date -u +%F' '%T)] scs_yield5 done" >> ~/work/queue7.log
else echo "[$(date -u +%F' '%T)] scs_yield5 FAILED (see ~/work/queue7_scs_yield5.log)" >> ~/work/queue7.log; fi
