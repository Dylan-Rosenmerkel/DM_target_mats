#!/bin/bash
# SrCd2Sb2 SOC-corrected response variant + C++ limits, after the two-model yield rerun (scs_yield3); reports into ~/work/queue5.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
until grep -qE "scs_yield3 (done|FAILED)" $DMT_WORK/queue5.log 2>/dev/null; do sleep 60; done
W=$DMT_WORK/dmchain/SrCd2Sb2/tb09_k664_r2z_ecut100
cd $DMT_REPO/src/analysis
if nice -n 5 python soc_correct_package.py $W SrCd2Sb2_tb09_k664_r2z_ecut100_lq.mrp.h5 ../../data/benchmarks/soc_jdos_SrCd2Sb2_nb80.json > $DMT_WORK/queue5_scs_soc.log 2>&1
then echo "[$(date -u +%T)] scs_soc done" >> $DMT_WORK/queue5.log; else echo "[$(date -u +%T)] scs_soc FAILED (see $DMT_WORK/queue5_scs_soc.log)" >> $DMT_WORK/queue5.log; fi
