#!/bin/bash
# SrCd2Sb2 with the round-2 yield model: ionization -> ccdarksens -> limits (response/package/large_q cached); reports into ~/work/queue5.log
cd /home/user/DM_target_mats/src; export OMP_NUM_THREADS=1
if nice -n 5 python -m dmchain run ../specs/SrCd2Sb2_ecut100.yaml > ~/work/queue5_scs_yield2.log 2>&1; then echo "[$(date -u +%T)] scs_yield2 done" >> ~/work/queue5.log
else echo "[$(date -u +%T)] scs_yield2 FAILED (see ~/work/queue5_scs_yield2.log)" >> ~/work/queue5.log; fi
