#!/bin/bash
# GaAs new-material end-to-end test, third attempt (relax-mode fix, HSE06 reference grid gap before setup switches), after queue 5b; reports into ~/work/queue5.log
until grep -q "queue 5b finished" ~/work/queue5.log 2>/dev/null; do sleep 60; done
cd /home/user/DM_target_mats/src; export OMP_NUM_THREADS=1
if python -m dmchain run ../specs/GaAs_newmaterial.yaml > ~/work/queue5_gaas_newmat3.log 2>&1; then echo "[$(date -u +%T)] gaas_newmat3 done" >> ~/work/queue5.log
else echo "[$(date -u +%T)] gaas_newmat3 FAILED (see ~/work/queue5_gaas_newmat3.log)" >> ~/work/queue5.log; fi
