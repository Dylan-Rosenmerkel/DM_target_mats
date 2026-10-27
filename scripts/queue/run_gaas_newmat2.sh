#!/bin/bash
# GaAs new-material end-to-end test, second attempt (after the HSE06 band-count and relax-mode fixes); reports into ~/work/queue5.log
cd /home/user/DM_target_mats/src; export OMP_NUM_THREADS=1
if python -m dmchain run ../specs/GaAs_newmaterial.yaml > ~/work/queue5_gaas_newmat2.log 2>&1; then echo "[$(date -u +%T)] gaas_newmat2 done" >> ~/work/queue5.log
else echo "[$(date -u +%T)] gaas_newmat2 FAILED (see ~/work/queue5_gaas_newmat2.log)" >> ~/work/queue5.log; fi
