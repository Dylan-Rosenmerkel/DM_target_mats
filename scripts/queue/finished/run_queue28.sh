#!/bin/bash
# Queue 28 (2026-11-25, user: "yes queue them"): Si near-threshold yield diagnostics (src/analysis/yield_si_diag.py)
#   1. holes  (hole ionization scaled)         2. temp (each photon dataset at its temperature)
#   3. ALDA loss function: specs/Si_alda.yaml (structure, response, package, large_q) built in parallel with
#   4. joint  (shared bulk model + per-experiment surface escape)        5. alda (benchmarks with the ALDA package)
# Steps skip finished work (json keys); relaunched by resume_all.sh. Log: ~/work/queue28.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue28.log; }
have(){ python3 -c "import json,sys; sys.exit(0 if '$1' in json.load(open('$R/data/benchmarks/yield_si_diag.json')) else 1)" 2>/dev/null; }
PK=$DMT_WORK/dmchain/Si/darkelf_recipe_alda/Si_darkelf_recipe_alda_lq.mrp.h5
if [ ! -f $PK ]; then
  log "ALDA Si package start (background)"
  ( cd src && python -m dmchain run ../specs/Si_alda.yaml --only structure,response,package,large_q >> $DMT_WORK/q28_alda_chain.log 2>&1 \
    && echo "[$(date -u +%F' '%T)] ALDA Si package done" >> $DMT_WORK/queue28.log || echo "[$(date -u +%F' '%T)] ALDA Si package FAILED (see $DMT_WORK/q28_alda_chain.log)" >> $DMT_WORK/queue28.log ) &
  ALDA=$!
fi
for m in holes temp joint; do
  if ! have $m; then
    log "$m start"; python src/analysis/yield_si_diag.py $m >> $DMT_WORK/q28_diag.log 2>&1 && log "$m done" || log "$m FAILED (see $DMT_WORK/q28_diag.log)"
  fi
done
[ -n "$ALDA" ] && wait $ALDA
if [ -f $PK ] && ! have alda; then
  log "alda start"; python src/analysis/yield_si_diag.py alda >> $DMT_WORK/q28_diag.log 2>&1 && log "alda done" || log "alda FAILED (see $DMT_WORK/q28_diag.log)"
fi
log "queue 28 finished"
