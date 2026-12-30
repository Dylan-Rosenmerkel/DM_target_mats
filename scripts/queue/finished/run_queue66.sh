#!/bin/bash
# Queue 66 (2026-12-10, user: "Should be 100 Si. Then we can try to calculate the transport across"):
# refined Si/Ge(001) ballistic transmission: 8x8 unshifted k_par grid (15 irreducible points incl. Gamma-bar, where the
# two kz Delta valleys of Si project), 0.1 eV steps. Reuses the converged SCF of queue 65 (tmp_tr); output suffix _g8.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
export IFX_PSEUDO=$DMT_WORK/interfaces/pseudo
L=$DMT_WORK/queue66.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
W=$DMT_WORK/interfaces/SiGe001
if [ ! -f $W/transmission_g8.json ]; then
  log "Si/Ge (001) transmission, 8x8 Gamma-centred k_par"
  nice -n 5 python research/interfaces/dft/qe_transmission.py --A Si --B Ge --work $W --np 2 --nk 8 --gamma --suffix _g8 >> $L 2>&1 \
    && log "Si/Ge transmission g8 done" || log "Si/Ge transmission g8 FAILED"
fi
log "queue 66 finished"
