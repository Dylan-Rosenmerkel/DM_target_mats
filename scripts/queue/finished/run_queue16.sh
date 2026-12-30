#!/bin/bash
# Queue 16 (2026-11-08, user: "run the next steps and keep them running"). Two lanes, 2 MPI ranks each; every step is skipped when its
# output exists, so resume_all.sh can relaunch after a container restart. Log: ~/work/queue16.log
#   lane A: SrSn2Sb2 r2SCAN+SOC lines through Gamma and L (k.p fit for the dense-k splice)  -> ~/work/densek_sb2/lines_r2scan_soc.json
#   lane B: SrSn2As2 kappa_bg k-convergence, r2SCAN RPA+LF optical limit at 10^3 and 12^3  -> ~/work/SrSn2As2/gpaw/kappa_r2scan_expt_k{10,12}.json
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue16.log; }
laneA(){
  mkdir -p $DMT_WORK/densek_sb2; cd $DMT_WORK/densek_sb2
  if [ ! -s lines_r2scan_soc.json ]; then log "A: SrSn2Sb2 lines start"
    mpiexec --allow-run-as-root -n 2 gpaw python $R/dft/narrow_gap_lines.py $DMT_WORK/dmchain/SrSn2Sb2/newmat $DMT_WORK/densek_sb2/lines_r2scan_soc.json >> laneA.log 2>&1 \
      && log "A: SrSn2Sb2 lines done" || log "A: SrSn2Sb2 lines FAILED"; fi
  if [ ! -s lines_kz_full.json ]; then log "A2: SrSn2Sb2 3-fold axis to the zone boundary start"
    KZ_FULL=0.338 mpiexec --allow-run-as-root -n 2 gpaw python $R/dft/narrow_gap_lines.py $DMT_WORK/dmchain/SrSn2Sb2/newmat $DMT_WORK/densek_sb2/lines_kz_full.json >> laneA.log 2>&1 \
      && log "A2: done" || log "A2: FAILED"; fi
}
laneB(){
  cd $DMT_WORK/SrSn2As2/gpaw
  for K in 10 12; do
    if [ ! -s kappa_r2scan_expt_k$K.json ]; then log "B: kappa k$K start"
      STRUCT=expt mpiexec --allow-run-as-root -n 2 gpaw python $R/dft/SrSn2As2/gpaw_eps.py $K gs eps >> laneB.log 2>&1 \
        && { log "B: kappa k$K done"; rm -f gs_r2scan_expt_k$K.gpw; } || { log "B: kappa k$K FAILED"; break; }; fi   # gpw (1.2-1.5 GB) is regenerable: disk full at k12 (2026-11-08)
  done
}
laneA & laneB & wait
log "queue 16 finished"
