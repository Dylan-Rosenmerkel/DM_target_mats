#!/bin/bash
# GaAs new-material test, 4th run: auto gap = mean(TB09, HSE06), no offset on valence s shells; after queue 5c
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
until grep -q "queue 5c finished" $DMT_WORK/queue5.log 2>/dev/null; do sleep 60; done
cd $DMT_REPO/src; export OMP_NUM_THREADS=1
if python -m dmchain run ../specs/GaAs_newmaterial.yaml --force response > $DMT_WORK/queue5_gaas_newmat4.log 2>&1; then echo "[$(date -u +%T)] gaas_newmat4 done" >> $DMT_WORK/queue5.log
else echo "[$(date -u +%T)] gaas_newmat4 FAILED (see $DMT_WORK/queue5_gaas_newmat4.log)" >> $DMT_WORK/queue5.log; fi
