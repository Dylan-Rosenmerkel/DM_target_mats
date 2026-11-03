#!/bin/bash
# Queue 10 (2026-10-29): SrCd2As2 through the full chain as a new material, after queue 9 (SrSn2Sb2). Log: ~/work/queue10.log
until grep -q "queue 9b finished" ~/work/queue9.log 2>/dev/null; do sleep 60; done
cd /home/user/DM_target_mats/src; export OMP_NUM_THREADS=1
echo "[$(date -u +%F' '%T)] srcd2as2 start" >> ~/work/queue10.log
if python -m dmchain run ../specs/SrCd2As2_newmaterial.yaml > ~/work/queue10_srcd2as2.log 2>&1; then echo "[$(date -u +%F' '%T)] srcd2as2 done" >> ~/work/queue10.log
else echo "[$(date -u +%F' '%T)] srcd2as2 FAILED (see ~/work/queue10_srcd2as2.log)" >> ~/work/queue10.log; fi
