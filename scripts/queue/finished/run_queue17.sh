#!/bin/bash
# Queue 17 (2026-11-17, user: "start the Z2 parity check for SrSn2As2"). Fu-Kane parity Z2 for SrSn2As2 (experimental structure) with
# PBE, r2SCAN and TB09 (SOC, 8^3 Gamma-centred grid); validated on Si (nu0 = 0) and alpha-Sn (nu0 = 1). Official gpaw_data setups
# (LDA setups needed by TB09). Each run is skipped when its json exists. Log: ~/work/queue17.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; mkdir -p $DMT_WORK/z2; cd $DMT_WORK/z2
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue17.log; }
for xc in pbe r2scan tb09; do
  if [ ! -s z2_srsn2as2_${xc}_k8.json ]; then log "z2 $xc start"
    mpiexec --allow-run-as-root -n 4 gpaw python $R/dft/SrSn2As2/z2_parity.py $xc srsn2as2 8 >> z2_srsn2as2.log 2>&1 \
      && log "z2 $xc done: $(grep -o '"nu0": [01]' z2_srsn2as2_${xc}_k8.json)" || log "z2 $xc FAILED"; fi
done
log "queue 17 finished"
