#!/bin/bash
# GaAs new-material test, 4th run: auto gap = mean(TB09, HSE06), no offset on valence s shells; after queue 5c
until grep -q "queue 5c finished" ~/work/queue5.log 2>/dev/null; do sleep 60; done
cd /home/user/DM_target_mats/src; export OMP_NUM_THREADS=1
if python -m dmchain run ../specs/GaAs_newmaterial.yaml --force response > ~/work/queue5_gaas_newmat4.log 2>&1; then echo "[$(date -u +%T)] gaas_newmat4 done" >> ~/work/queue5.log
else echo "[$(date -u +%T)] gaas_newmat4 FAILED (see ~/work/queue5_gaas_newmat4.log)" >> ~/work/queue5.log; fi
