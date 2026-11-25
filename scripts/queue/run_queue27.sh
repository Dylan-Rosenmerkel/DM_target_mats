#!/bin/bash
# Queue 27 (2026-11-25, user: "set up code for g in case"): item g of the yield plan, the evaluation that decides whether it is worth it.
#   1. GPAW electron-phonon workflow for Si (src/analysis/eph_si.py rates: LCAO dzp, 3x3x3 supercell, 8^3 k/q; resumable cache)
#   2. eph_si.py eval: first-principles phonon rates vs the fitted D; cascade with no fitted constant vs Lewis 2025
#   3. fullband_si.py: full-band MC vs Lewis (and vs the energy-only cascade with factors in yield_variants.json)
# Waits for queue 26 (CPU). Low priority. Relaunched by resume_all.sh. Log: ~/work/queue27.log
export OMP_NUM_THREADS=1; R=/home/user/DM_target_mats; cd $R/src/analysis
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue27.log; }
until grep -q "queue 26 finished" ~/work/queue26.log 2>/dev/null; do sleep 120; done
if [ ! -f ~/work/eph/Si/elph_result.npz ]; then
  log "Si e-ph workflow start"
  nice -n 10 mpiexec --allow-run-as-root -n 2 gpaw python eph_si.py rates >> ~/work/q27_eph.log 2>&1 && log "Si e-ph done" || log "Si e-ph FAILED (see ~/work/q27_eph.log)"
fi
if [ -f ~/work/eph/Si/elph_result.npz ] && [ ! -f $R/data/benchmarks/eph_si.json ]; then
  nice -n 10 python eph_si.py eval >> ~/work/q27_eph.log 2>&1 && log "e-ph eval done" || log "e-ph eval FAILED (see ~/work/q27_eph.log)"
fi
if [ ! -f $R/data/benchmarks/fullband_si.json ]; then
  N_EVENTS=400 nice -n 10 python fullband_si.py >> ~/work/q27_fullband.log 2>&1 && log "full-band MC done" || log "full-band MC FAILED (see ~/work/q27_fullband.log)"
fi
log "queue 27 finished"
