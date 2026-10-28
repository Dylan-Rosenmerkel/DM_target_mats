#!/bin/bash
# SrCd2Sb2 8x8x6 production: yield round 3 (Si near-threshold constraint) -> card -> limits. Reports into ~/work/queue6.log
cd /home/user/DM_target_mats/src; export OMP_NUM_THREADS=1
if python -m dmchain run ../specs/SrCd2Sb2_ecut100_k886.yaml > ~/work/queue6_scs_yield4.log 2>&1; then echo "[$(date -u +%T)] scs_yield4 done" >> ~/work/queue6.log
else echo "[$(date -u +%T)] scs_yield4 FAILED (see ~/work/queue6_scs_yield4.log)" >> ~/work/queue6.log; fi
