#!/bin/bash
# Queue 26 (2026-11-25, user: "start trying all of these"): near-threshold yield improvements a-f against the Si data and on SrSn2As2
# (src/analysis/yield_variants.py; docs/theory/yield_model_next.md).
#   1. SrSn2As2 full-grid bands (N = 16) + momentum-conserving factor (src/analysis/ii_material.py ws:...): for item b on a target
#   2. waits for the Si inputs (queue 23), then yield_variants.py (narrow + si) -> data/benchmarks/yield_variants.json
# Low priority. Steps skip finished work; relaunched by resume_all.sh. Log: ~/work/queue26.log
export OMP_NUM_THREADS=1; R=/home/user/DM_target_mats; cd $R/src/analysis
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue26.log; }
WS=ws:~/work/dmchain/SrSn2As2/newmat
if [ ! -f ~/work/ii/SrSn2As2_newmat_bands_N16.npz ]; then
  nice -n 10 mpiexec --allow-run-as-root -n 2 gpaw python ii_material.py bands $WS 16 >> ~/work/q26_bands.log 2>&1 && log "SrSn2As2 bands done" || log "SrSn2As2 bands FAILED (see ~/work/q26_bands.log)"
fi
if [ ! -f $R/data/benchmarks/ii_SrSn2As2_newmat.json ] && [ -f ~/work/ii/SrSn2As2_newmat_bands_N16.npz ]; then
  nice -n 10 python ii_material.py phase $WS 16 >> ~/work/q26_bands.log 2>&1 && log "SrSn2As2 factor: $(grep thresholds ~/work/q26_bands.log | tail -1)" || log "SrSn2As2 factor FAILED"
fi
until [ -f ~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5 ] && [ -f ~/work/yield_univ/Si_dosx.npz ]; do
  grep -q "queue 23 finished" ~/work/queue23.log 2>/dev/null && break; sleep 120; done
log "variants start"
N_EVENTS=6000 nice -n 10 python yield_variants.py narrow si >> ~/work/q26_variants.log 2>&1 && log "variants done" || log "variants FAILED (see ~/work/q26_variants.log)"
log "queue 26 finished"
