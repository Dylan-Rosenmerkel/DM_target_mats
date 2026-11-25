#!/bin/bash
# Queue 26 (2026-11-25; SILICON ONLY per user "just focus on silicon for now"):
#   1. src/analysis/yield_variants.py si: items a-e on Si against Lewis 2025 -> data/benchmarks/yield_variants.json
#   2. src/analysis/yield_fit_si.py: per variant, D fitted to Si's own data (Lewis p2, Skipper eps and Fano) -> data/benchmarks/yield_fit_si.json
# Steps skip finished work; relaunched by resume_all.sh. Log: ~/work/queue26.log
export OMP_NUM_THREADS=1; R=/home/user/DM_target_mats; cd $R/src/analysis
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue26.log; }
if ! python3 -c "import json,sys; j=json.load(open('$R/data/benchmarks/yield_variants.json')); sys.exit(0 if len(j.get('si',{}).get('models',{}))>=8 else 1)" 2>/dev/null; then
  log "Si variants start"
  N_EVENTS=6000 python yield_variants.py si >> ~/work/q26_variants.log 2>&1 && log "Si variants done" || log "Si variants FAILED (see ~/work/q26_variants.log)"
fi
if ! python3 -c "import json,sys; j=json.load(open('$R/data/benchmarks/yield_fit_si.json')); sys.exit(0 if 'kcC_vert_loss_T' in j else 1)" 2>/dev/null; then
  log "Si-only fit start"
  N_EVENTS=3000 python yield_fit_si.py >> ~/work/q26_fit.log 2>&1 && log "Si-only fit done" || log "Si-only fit FAILED (see ~/work/q26_fit.log)"
fi
log "queue 26 finished"
