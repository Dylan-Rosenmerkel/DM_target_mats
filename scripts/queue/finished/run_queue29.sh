#!/bin/bash
# Queue 29 (2026-11-25, user: "start with the open items 1 and 2"): item 2 = validate the first-principles phonon rates.
# The dzp run (queue 27) gave electron rates 41x the fitted model; the mode split shows the excess is the ACOUSTIC branch (sum-rule
# violation, |g| flat in q), optical within x1-3.5. Test whether a larger LCAO basis (tzp) reduces the acoustic artefact:
#   1. generate the Si tzp basis (gpaw-basis, ~/work/gpaw_basis) if missing
#   2. GPAW e-ph workflow with basis tzp, 3x3x3 supercell, 7^3 k/q, one rank (resumable displacement cache) -> ~/work/eph/Si_tzp
#   3. eph_si.py eval_modes -> data/benchmarks/eph_si_modes_tzp.json
# Relaunched by resume_all.sh. Log: ~/work/queue29.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R/src/analysis
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue29.log; }
B=$DMT_WORK/gpaw_basis; mkdir -p $B
[ -f $B/Si.tzp.basis ] || (cd $B && gpaw-basis -t tzp Si > gen.log 2>&1) || { log "tzp basis generation FAILED"; exit 1; }
export GPAW_SETUP_PATH=$B:/usr/local/lib/python3.13/site-packages/gpaw_data/setups:/usr/local/lib/python3.13/dist-packages/gpaw_data/setups
export EPH_BASIS=tzp EPH_WORK=$DMT_WORK/eph/Si_tzp
if [ ! -f $DMT_WORK/eph/Si_tzp/elph_result.npz ]; then
  log "Si e-ph tzp workflow start"
  nice -n 5 mpiexec --allow-run-as-root -n 1 gpaw python eph_si.py rates >> $DMT_WORK/q29_eph.log 2>&1 && log "Si e-ph tzp done" || { log "Si e-ph tzp FAILED (see $DMT_WORK/q29_eph.log)"; exit 1; }
fi
until [ -f $DMT_WORK/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5 ]; do sleep 120; done
if [ ! -f $R/data/benchmarks/eph_si_modes_tzp.json ]; then
  python eph_si.py eval_modes >> $DMT_WORK/q29_eph.log 2>&1 && log "tzp eval_modes done" || log "tzp eval_modes FAILED (see $DMT_WORK/q29_eph.log)"
fi
log "queue 29 finished"
