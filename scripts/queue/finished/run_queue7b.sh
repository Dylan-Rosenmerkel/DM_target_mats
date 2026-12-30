#!/bin/bash
# Queue 7b: round-4 yield fit (first-principles ee rates) once the calibration loss functions exist (after queue 7). Log: ~/work/queue7.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
until grep -q "queue 7 finished" $DMT_WORK/queue7.log 2>/dev/null; do sleep 60; done
cd $DMT_REPO/src/analysis; export OMP_NUM_THREADS=1
if nice -n 5 python yield_fit_v4.py > $DMT_WORK/queue7_yieldfit4.log 2>&1; then echo "[$(date -u +%F' '%T)] yieldfit4 done" >> $DMT_WORK/queue7.log
else echo "[$(date -u +%F' '%T)] yieldfit4 FAILED (see $DMT_WORK/queue7_yieldfit4.log)" >> $DMT_WORK/queue7.log; fi
