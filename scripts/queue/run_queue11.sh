#!/bin/bash
# Queue 11: SrSn2As2 full chain after queue 10 (SrCd2As2); then SrSn2Sb2 full rerun (2026-11-01: response fix for SOC-only gaps).
until grep -qE "srcd2as2 (done|FAILED)" ~/work/queue10.log 2>/dev/null; do sleep 60; done
cd /home/user/DM_target_mats/src; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue11.log; }
log "srsn2as2 start"
if python -m dmchain run ../specs/SrSn2As2_newmaterial.yaml > ~/work/queue11_srsn2as2.log 2>&1; then log "srsn2as2 done"; else log "srsn2as2 FAILED (see ~/work/queue11_srsn2as2.log)"; fi
log "srsn2sb2 full rerun start (response fix: SOC-only gap)"
if python -m dmchain run ../specs/SrSn2Sb2_newmaterial.yaml >> ~/work/queue9_srsn2sb2.log 2>&1; then log "srsn2sb2 rerun done"; else log "srsn2sb2 rerun FAILED"; fi
log "queue 11 finished"
