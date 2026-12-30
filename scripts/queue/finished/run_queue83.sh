#!/bin/bash
# Queue 83 (2026-12-17). Retry of the Al2O3 tunnel-barrier complex band structure (queue 80): pwcond.x aborted with
# "double free or corruption" inside compbs_2 (SCF is fine, scf.done kept). Cause (2026-12-18): a heap overflow in QE 7.3.1
# compbs_2.f90 (vecaux used for a noins x ntot product, noins 414 > ntot 290); fixed by scripts/patches/qe731_pwcond_compbs2.patch.
# HfO2 is not retried: PWCOND cannot handle the l=3 (4f) projectors of the Hf pseudo ("four: ls not programmed").
# After queue 73.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue83.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue73.log 2>/dev/null | grep -q "queue 73 finished"; do sleep 120; done
R=research/interfaces/results/tunnel_cbs.json
if python3 -c "import json,sys; sys.exit(0 if 'Al2O3' in json.load(open('$R')) else 1)"; then log "Al2O3 already in $R, skip"; else
  log "Al2O3: pwcond.x CBS (patched pwcond), 4 ranks"
  rm -f $DMT_WORK/interfaces/cbs/Al2O3/tmp/al2o3.wfc[0-9]*
  nice -n 5 python research/interfaces/dft/qe_cbs.py --mat Al2O3 --np 4 >> $DMT_WORK/queue83_Al2O3.log 2>&1 \
    && log "Al2O3 done: $(tail -n1 $DMT_WORK/queue83_Al2O3.log | cut -c1-150)" || log "Al2O3 FAILED (see queue83_Al2O3.log)"
fi
log "queue 83 finished"
