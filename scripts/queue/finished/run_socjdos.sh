#!/bin/bash
# SOC joint-DOS estimate (rerun after the TB09/SOC fix), low priority next to queue 5; reports into ~/work/queue5.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
cd $DMT_REPO/src/analysis
if SOC_NB=${SOC_NB:-50} OMP_NUM_THREADS=1 nice -n 10 gpaw python soc_jdos.py > $DMT_WORK/queue5_socjdos_nb${SOC_NB:-50}.log 2>&1; then echo "[$(date -u +%T)] socjdos_nb${SOC_NB:-50} done" >> $DMT_WORK/queue5.log
else echo "[$(date -u +%T)] socjdos_nb${SOC_NB:-50} FAILED" >> $DMT_WORK/queue5.log; fi
