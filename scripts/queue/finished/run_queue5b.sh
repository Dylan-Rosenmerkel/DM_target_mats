#!/bin/bash
# Queue 5b (2026-10-28): items built but not yet run, after queue 5. Resumable (markers in ~/work/q5). Log: ~/work/queue5.log
# 1 Si tetrahedron + eigenvalue scissor (specs/Si_tetra.yaml) vs the eta -> 0 package   2 SrCd2Sb2 response k-convergence 8x8x6 vs 6x6x4
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
set -u
R=$DMT_REPO; Q=$DMT_WORK/q5; mkdir -p $Q; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue5.log; }
step(){ local n=$1; shift; [ -f $Q/$n.done ] && { log "$n already done"; return 0; }; log "$n start"; if "$@" >> $DMT_WORK/queue5_$n.log 2>&1; then touch $Q/$n.done; log "$n done"; else log "$n FAILED (see $DMT_WORK/queue5_$n.log)"; fi; }
until grep -q "queue 5 finished" $DMT_WORK/queue5.log 2>/dev/null && grep -qE "gaas_newmat2 (done|FAILED)" $DMT_WORK/queue5.log; do sleep 60; done
D=$DMT_WORK/dmchain
cd $R/src
step si_tetra python -m dmchain run ../specs/Si_tetra.yaml --only structure,response,package
step si_tetra_cmp python analysis/compare_packages.py Si_tetra_vs_eta0 $D/Si/darkelf_recipe/Si_darkelf_recipe.mrp.h5 $D/Si/tetra/Si_tetra.mrp.h5
step scs_k886 python -m dmchain run ../specs/SrCd2Sb2_k886.yaml --only structure,response,package
step scs_k886_cmp python analysis/compare_packages.py SrCd2Sb2_k886_vs_k664 $D/SrCd2Sb2/tb09_k664_r2z/SrCd2Sb2_tb09_k664_r2z.mrp.h5 $D/SrCd2Sb2/tb09_k886_r2z/SrCd2Sb2_tb09_k886_r2z.mrp.h5
log "queue 5b finished"
