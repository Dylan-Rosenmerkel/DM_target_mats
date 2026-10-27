#!/bin/bash
# SrCd2Sb2: yield tables of both cascade models + limits for every variant (yield-model band at low mass); after queue 5b
until grep -q "queue 5b finished" ~/work/queue5.log 2>/dev/null; do sleep 60; done
cd /home/user/DM_target_mats/src; export OMP_NUM_THREADS=1
if nice -n 5 python -m dmchain run ../specs/SrCd2Sb2_ecut100.yaml > ~/work/queue5_scs_yield3.log 2>&1; then echo "[$(date -u +%T)] scs_yield3 done" >> ~/work/queue5.log
else echo "[$(date -u +%T)] scs_yield3 FAILED (see ~/work/queue5_scs_yield3.log)" >> ~/work/queue5.log; fi
