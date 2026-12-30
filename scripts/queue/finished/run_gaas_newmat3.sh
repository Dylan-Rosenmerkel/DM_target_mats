#!/bin/bash
# GaAs new-material end-to-end test, third attempt (relax-mode fix, HSE06 reference grid gap before setup switches), after queue 5b; reports into ~/work/queue5.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
until grep -q "queue 5b finished" $DMT_WORK/queue5.log 2>/dev/null; do sleep 60; done
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
if python -m dmchain run ../specs/GaAs_newmaterial.yaml > $DMT_WORK/queue5_gaas_newmat3.log 2>&1; then echo "[$(date -u +%T)] gaas_newmat3 done" >> $DMT_WORK/queue5.log
else echo "[$(date -u +%T)] gaas_newmat3 FAILED (see $DMT_WORK/queue5_gaas_newmat3.log)" >> $DMT_WORK/queue5.log; fi
