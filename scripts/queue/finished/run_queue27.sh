#!/bin/bash
# Queue 27 (2026-11-25, user: "set up code for g in case"): item g of the yield plan, the evaluation that decides whether it is worth it.
#   1. GPAW electron-phonon workflow for Si (src/analysis/eph_si.py rates: LCAO dzp, 3x3x3 supercell, 8^3 k/q; resumable cache)
#   2. eph_si.py eval: first-principles phonon rates vs the fitted D; cascade with no fitted constant vs Lewis 2025
#   3. fullband_si.py: full-band MC vs Lewis (and vs the energy-only cascade with factors in yield_variants.json)
# e-ph rates on ONE rank: gpaw.elph bloch_matrix requires all k-points on one process (kpt_comm.size == 1; displacements are cached).
# The e-ph workflow starts immediately (2026-11-25: yield work prioritised); eval and full-band MC wait for the Si inputs (queue 23). Relaunched by resume_all.sh. Log: ~/work/queue27.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R/src/analysis
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue27.log; }
if [ ! -f $DMT_WORK/eph/Si/elph_result.npz ]; then
  log "Si e-ph workflow start"
  mpiexec --allow-run-as-root -n 1 gpaw python eph_si.py rates >> $DMT_WORK/q27_eph.log 2>&1 && log "Si e-ph done" || log "Si e-ph FAILED (see $DMT_WORK/q27_eph.log)"
fi
until [ -f $DMT_WORK/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5 ] && [ -f $DMT_WORK/yield_univ/Si_dosx.npz ]; do
  grep -q "queue 23 finished" $DMT_WORK/queue23.log 2>/dev/null && break; sleep 120; done
if [ -f $DMT_WORK/eph/Si/elph_result.npz ] && [ ! -f $R/data/benchmarks/eph_si.json ]; then
  python eph_si.py eval >> $DMT_WORK/q27_eph.log 2>&1 && log "e-ph eval done" || log "e-ph eval FAILED (see $DMT_WORK/q27_eph.log)"
fi
if [ ! -f $R/data/benchmarks/fullband_si.json ]; then
  N_EVENTS=400 python fullband_si.py >> $DMT_WORK/q27_fullband.log 2>&1 && log "full-band MC done" || log "full-band MC FAILED (see $DMT_WORK/q27_fullband.log)"
fi
log "queue 27 finished"
