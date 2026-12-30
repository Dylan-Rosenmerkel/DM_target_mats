#!/bin/bash
# Queue 23 (2026-11-25, user: "start work on the model near the gap"): near-threshold yield, plan step 1 (docs/theory/yield_model_next.md).
#   1. rebuild the Si inputs of the cascade (lost with ~/work): the Si loss-function package (specs/Si.yaml: structure, response,
#      package, large_q) and the extended Si DOS (src/analysis/yield_dos_ext.py -> ~/work/yield_univ/Si_dosx.npz)
#   2. src/analysis/yield_si_benchmark.py: CascadeELF (and p100K) vs measured Si data -> data/benchmarks/yield_si_benchmark.json
# Low priority beside the GW (queue 20). Steps skip finished work; relaunched by scripts/queue/resume_all.sh. Log: ~/work/queue23.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue23.log; }
if [ ! -f $DMT_WORK/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5 ]; then
  log "Si package start"
  (cd src && python -m dmchain run ../specs/Si.yaml --only structure,response,package,large_q >> $DMT_WORK/q23_si_chain.log 2>&1) \
    && log "Si package done" || log "Si package FAILED (see $DMT_WORK/q23_si_chain.log)"
fi
if [ ! -f $DMT_WORK/yield_univ/Si_dosx.npz ]; then
  log "Si extended DOS start"
  (cd src/analysis && mpiexec --allow-run-as-root -n 2 gpaw python yield_dos_ext.py Si >> $DMT_WORK/q23_si_dos.log 2>&1) \
    && log "Si extended DOS done" || log "Si extended DOS FAILED (see $DMT_WORK/q23_si_dos.log)"
fi
if [ -f src/analysis/yield_si_benchmark.py ]; then
  log "Si benchmark start"
  python src/analysis/yield_si_benchmark.py >> $DMT_WORK/q23_bench.log 2>&1 && log "Si benchmark done" || log "Si benchmark FAILED (see $DMT_WORK/q23_bench.log)"
fi
log "queue 23 finished"
