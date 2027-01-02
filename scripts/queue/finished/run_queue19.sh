#!/bin/bash
# Queue 19 (2026-11-17, user: "do whatever your recommendation is, queue ZPR after HSE06"). Waits for queue 18 (whose last step is the
# HSE06 parity run on a 4^3 grid). Then:
#  1. if that HSE06 run did not finish (killed for time, or failed): HSE06 parity on a 2^3 grid (still contains all 8 TRIMs) and, for
#     the k-grid error of the Gamma gap, r2SCAN parity on the same 2^3 grid (compare with the 8^3 r2SCAN result, 47.1 meV);
#  2. ZPR of the Gamma gap with TB09 (dft/SrSn2As2/zpr_run.py, same 2x2x2 supercell and PBE force constants as the r2SCAN ZPR of
#     2026-10-26, -10.7 +- 1.0 meV); force constants recomputed (the phonopy files were lost with ~/work).
# Steps are skipped when their outputs exist; resume_all.sh relaunches the queue. Log: ~/work/queue19.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue19.log; }
until grep -q "queue 18 finished" $DMT_WORK/queue18.log 2>/dev/null; do sleep 60; done
mkdir -p $DMT_WORK/z2 && cd $DMT_WORK/z2
if [ ! -f $DMT_WORK/q18/hse06.done ]; then
  for xc in r2scan hse06; do
    if [ ! -s z2_srsn2as2_${xc}_k2.json ]; then log "z2 $xc 2^3 start"
      ECUT=400 mpiexec --allow-run-as-root -n 4 gpaw python $R/dft/SrSn2As2/z2_parity.py $xc srsn2as2 2 >> z2_k2.log 2>&1 \
        && log "z2 $xc 2^3 done: $(grep -o '"nu0": [01]' z2_srsn2as2_${xc}_k2.json)" || log "z2 $xc 2^3 FAILED"; fi
  done
fi
# 2026-11-18: the HSE06 2^3 run gave nu0 = 1 but impure parities (min |p| 0.03 at L, scalar |xi| 0.26 at Gamma): HSE06 splits states
# that are degenerate by symmetry by more than the 2 meV grouping tolerance, so opposite-parity partners were not resolved. Rerun with
# a 30 meV tolerance (TAG _deg30; the grouping only diagonalizes parity within groups, so a wider tolerance cannot mix parities).
if [ ! -s z2_srsn2as2_hse06_k2_deg30.json ]; then log "z2 hse06 2^3 DEGTOL=0.03 start"
  ECUT=400 DEGTOL=0.03 TAG=_deg30 mpiexec --allow-run-as-root -n 4 gpaw python $R/dft/SrSn2As2/z2_parity.py hse06 srsn2as2 2 >> z2_k2.log 2>&1 \
    && log "z2 hse06 2^3 deg30 done: $(grep -o '"nu0": [01]' z2_srsn2as2_hse06_k2_deg30.json)" || log "z2 hse06 2^3 deg30 FAILED"; fi
# 2026-11-18 02:10: deg30 still impure (0.03 at L, 0.29 at Gamma) -> not a grouping problem: GPAW's hybrid states are mixtures within the
# occupied subspace. z2_parity.py now also counts N_odd = (nval - Tr P|occ)/2 over the occupied SOC subspace (rotation invariant;
# validated Si nu0_trace=0, alpha-Sn 1). Rerun r2SCAN (control) and HSE06 at 2^3 with TAG _tr.
for xc in r2scan hse06; do
  if [ ! -s z2_srsn2as2_${xc}_k2_tr.json ]; then log "z2 $xc 2^3 trace start"
    ECUT=400 TAG=_tr mpiexec --allow-run-as-root -n 4 gpaw python $R/dft/SrSn2As2/z2_parity.py $xc srsn2as2 2 >> z2_k2.log 2>&1 \
      && log "z2 $xc 2^3 trace done: $(grep -oE '"nu0(_trace)?": [01]' z2_srsn2as2_${xc}_k2_tr.json | tr '\n' ' ')" || log "z2 $xc 2^3 trace FAILED"; fi
done
mkdir -p $DMT_WORK/zpr_tb09 && cd $DMT_WORK/zpr_tb09
if ! grep -q ZPR_Gamma_meV zpr_SrSn2As2.json 2>/dev/null; then log "ZPR TB09 start"
  XC=tb09 OMP_NUM_THREADS=2 GPAW_PAR='{"domain": 1, "band": 1}' mpiexec --allow-run-as-root -n 2 gpaw python $R/dft/SrSn2As2/zpr_run.py >> zpr_tb09.log 2>&1 \
    && log "ZPR TB09 done: $(grep -o '"ZPR_Gamma_meV": [-0-9.e]*' zpr_SrSn2As2.json)" || log "ZPR TB09 FAILED"; fi
log "queue 19 finished"
