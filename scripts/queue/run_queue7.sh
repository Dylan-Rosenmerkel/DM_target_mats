#!/bin/bash
# Queue 7 (2026-10-28): loss functions of the yield calibration set for the first-principles (dielectric) cascade. Resumable.
# Si, Ge: add the large-q tail to the existing packages; GaAs, diamond, CdTe: response + package + large_q (~1 h each on 4 cores).
set -u
Q=~/work/q7; mkdir -p $Q; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue7.log; }
step(){ local n=$1; shift; [ -f $Q/$n.done ] && { log "$n already done"; return 0; }; log "$n start"; if "$@" >> ~/work/queue7_$n.log 2>&1; then touch $Q/$n.done; log "$n done"; else log "$n FAILED (see ~/work/queue7_$n.log)"; fi; }
cd /home/user/DM_target_mats/src
step si_lq python -m dmchain run ../specs/Si.yaml --only large_q
step ge_lq python -m dmchain run ../specs/Ge.yaml --only large_q
for m in GaAs C CdTe; do step elf_$m python -m dmchain run ../specs/yieldcal_$m.yaml --only structure,response,package,large_q; done
log "queue 7 finished"
