#!/bin/bash
# Queue 7b: round-4 yield fit (first-principles ee rates) once the calibration loss functions exist (after queue 7). Log: ~/work/queue7.log
until grep -q "queue 7 finished" ~/work/queue7.log 2>/dev/null; do sleep 60; done
cd /home/user/DM_target_mats/src/analysis; export OMP_NUM_THREADS=1
if nice -n 5 python yield_fit_v4.py > ~/work/queue7_yieldfit4.log 2>&1; then echo "[$(date -u +%F' '%T)] yieldfit4 done" >> ~/work/queue7.log
else echo "[$(date -u +%F' '%T)] yieldfit4 FAILED (see ~/work/queue7_yieldfit4.log)" >> ~/work/queue7.log; fi
