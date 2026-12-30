#!/bin/bash
# Queue 8 (2026-10-28): yield round 5 (Froehlich term) || SrCd2Sb2 main result with SOC (soc stage + downstream). Log: ~/work/queue8.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
set -u
Q=$DMT_WORK/q8; mkdir -p $Q; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue8.log; }
step(){ local n=$1; shift; [ -f $Q/$n.done ] && { log "$n already done"; return 0; }; log "$n start"; if "$@" >> $DMT_WORK/queue8_$n.log 2>&1; then touch $Q/$n.done; log "$n done"; else log "$n FAILED (see $DMT_WORK/queue8_$n.log)"; fi; }
cd $DMT_REPO/src/analysis
( step yieldfit5 nice -n 5 python yield_fit_v5.py ) &
FIT=$!
cp $DMT_WORK/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits.json $DMT_WORK/scs_k886_limits_elf_nosoc.json
cd $DMT_REPO/src
step scs_soc_main python -m dmchain run ../specs/SrCd2Sb2_ecut100_k886.yaml
step scs_soc_cmp python analysis/compare_limits.py SrCd2Sb2_main_soc_vs_nosoc_elf $DMT_WORK/scs_k886_limits_elf_nosoc.json $DMT_WORK/dmchain/SrCd2Sb2/tb09_k886_r2z_ecut100/limits.json
wait $FIT
log "queue 8 finished"
