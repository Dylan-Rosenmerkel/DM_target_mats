#!/bin/bash
# Queue 24 (2026-11-25): near-threshold yield, plan step 2: momentum-conserving impact-ionization threshold for Si from its DFT bands
# (src/analysis/ii_si.py; dmtargets.ii_kspace), then the Si benchmark again with the momentum-conserving variant (needs queue 23's inputs).
# Low priority beside the GW. Steps skip finished work; relaunched by scripts/queue/resume_all.sh. Log: ~/work/queue24.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R/src/analysis
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue24.log; }
if [ ! -f $DMT_WORK/ii/Si_bands_N24.npz ]; then
  log "Si full-BZ bands start"
  mpiexec --allow-run-as-root -n 2 gpaw python ii_si.py bands >> $DMT_WORK/q24_bands.log 2>&1 && log "bands done" || log "bands FAILED (see $DMT_WORK/q24_bands.log)"
fi
if [ ! -f $R/data/benchmarks/ii_si.json ]; then
  python ii_si.py phase >> $DMT_WORK/q24_phase.log 2>&1 && log "phase space done: $(tail -1 $DMT_WORK/q24_phase.log)" || log "phase FAILED (see $DMT_WORK/q24_phase.log)"
fi
until grep -qE "Si benchmark (done|FAILED)|queue 23 finished" $DMT_WORK/queue23.log 2>/dev/null; do sleep 120; done
if [ -f $DMT_WORK/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5 ] && [ -f $DMT_WORK/yield_univ/Si_dosx.npz ]; then
  log "benchmark with momentum-conserving variant start"
  python yield_si_benchmark.py >> $DMT_WORK/q24_bench.log 2>&1 && log "benchmark done" || log "benchmark FAILED (see $DMT_WORK/q24_bench.log)"
fi
log "queue 24 finished"
