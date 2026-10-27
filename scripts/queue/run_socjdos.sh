#!/bin/bash
# SOC joint-DOS estimate (rerun after the TB09/SOC fix), low priority next to queue 5; reports into ~/work/queue5.log
cd /home/user/DM_target_mats/src/analysis
if OMP_NUM_THREADS=1 nice -n 10 gpaw python soc_jdos.py > ~/work/queue5_socjdos2.log 2>&1; then echo "[$(date -u +%T)] socjdos2 done" >> ~/work/queue5.log
else echo "[$(date -u +%T)] socjdos2 FAILED (see ~/work/queue5_socjdos2.log)" >> ~/work/queue5.log; fi
