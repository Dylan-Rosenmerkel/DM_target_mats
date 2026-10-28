#!/bin/bash
# Queue 6 (2026-10-28): yield fit with Si near-threshold constraint || SOC as a chain stage (SrCd2Sb2 8x8x6 variant). Log: ~/work/queue6.log
set -u
Q=~/work/q6; mkdir -p $Q; export OMP_NUM_THREADS=1; D=~/work/dmchain/SrCd2Sb2; R=/home/user/DM_target_mats
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue6.log; }
step(){ local n=$1; shift; [ -f $Q/$n.done ] && { log "$n already done"; return 0; }; log "$n start"; if "$@" >> ~/work/queue6_$n.log 2>&1; then touch $Q/$n.done; log "$n done"; else log "$n FAILED (see ~/work/queue6_$n.log)"; fi; }
cd $R/src/analysis
( step yieldfit3 nice -n 5 python yield_fit_v3.py ) &
FIT=$!
if [ ! -d $D/tb09_k886_r2z_ecut100_soc ]; then                  # reuse the production response: copy, drop downstream markers
  mkdir -p $D/tb09_k886_r2z_ecut100_soc
  cp -a $D/tb09_k886_r2z_ecut100/{structure.json,response.npz,response_eta2.npz,gs.txt,dos_target_x.npz,.done_structure.json,.done_response.json} $D/tb09_k886_r2z_ecut100_soc/
  for f in SrCd2Sb2_tb09_k886_r2z_ecut100.mrp.h5 SrCd2Sb2_tb09_k886_r2z_ecut100_eta0.05.mrp.h5; do cp -a $D/tb09_k886_r2z_ecut100/$f $D/tb09_k886_r2z_ecut100_soc/${f/ecut100/ecut100_soc}; done
fi
cd $R/src
step soc_chain python -m dmchain run ../specs/SrCd2Sb2_ecut100_k886_soc.yaml
step soc_cmp python analysis/compare_limits.py SrCd2Sb2_k886_soc_vs_nosoc $D/tb09_k886_r2z_ecut100/limits.json $D/tb09_k886_r2z_ecut100_soc/limits.json
wait $FIT
log "queue 6 finished"
