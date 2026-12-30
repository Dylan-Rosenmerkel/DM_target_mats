#!/bin/bash
# Queue 5c: SrCd2Sb2 k-point convergence (10x10x8 at 50 eV) and the 8x8x6 production chain (100 eV); after the tetrahedron check
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
set -u
Q=$DMT_WORK/q5; export OMP_NUM_THREADS=1; D=$DMT_WORK/dmchain
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue5.log; }
step(){ local n=$1; shift; [ -f $Q/$n.done ] && { log "$n already done"; return 0; }; log "$n start"; if "$@" >> $DMT_WORK/queue5_$n.log 2>&1; then touch $Q/$n.done; log "$n done"; else log "$n FAILED (see $DMT_WORK/queue5_$n.log)"; fi; }
until grep -qE "tetra_check (done|FAILED)" $DMT_WORK/queue5.log 2>/dev/null; do sleep 60; done
cd $DMT_REPO/src
step scs_k10108 python -m dmchain run ../specs/SrCd2Sb2_k10108.yaml --only structure,response,package
step scs_k10108_cmp python analysis/compare_packages.py SrCd2Sb2_k10108_vs_k886 $D/SrCd2Sb2/tb09_k886_r2z/SrCd2Sb2_tb09_k886_r2z.mrp.h5 $D/SrCd2Sb2/tb09_k10108_r2z/SrCd2Sb2_tb09_k10108_r2z.mrp.h5
cp -n $D/SrCd2Sb2/tb09_k664_r2z_ecut100/dos_target_x.npz $D/SrCd2Sb2/tb09_k886_r2z_ecut100/ 2>/dev/null || { mkdir -p $D/SrCd2Sb2/tb09_k886_r2z_ecut100; cp $D/SrCd2Sb2/tb09_k664_r2z_ecut100/dos_target_x.npz $D/SrCd2Sb2/tb09_k886_r2z_ecut100/; }
step scs_prod_k886 python -m dmchain run ../specs/SrCd2Sb2_ecut100_k886.yaml
log "queue 5c finished"
