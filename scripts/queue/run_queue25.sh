#!/bin/bash
# Queue 25 (2026-11-25, user: "can this be applied to more than silicon? take into account the most recent low-yield measurement"):
# round-7 yield fit with the momentum-conserving impact-ionization threshold for all calibration materials and the Lewis 2025 Si data.
#   1. rebuild the calibration packages (Ge, GaAs, C, CdTe: structure, response, package, large_q) and extended DOS (lost with ~/work)
#   2. momentum-conserving factors from each material's own bands (src/analysis/ii_material.py, N = 20)
#   3. src/analysis/yield_fit_v7.py -> data/benchmarks/yield_fit_v7.json
# Starts immediately (2026-11-25: yield work prioritised, GW/ZrTe5 paused); only the fit waits for the Si inputs (queue 23). Steps skip finished work; relaunched by resume_all.sh. Log: ~/work/queue25.log
export OMP_NUM_THREADS=1; R=/home/user/DM_target_mats
log(){ echo "[$(date -u +%F' '%T)] $*" >> ~/work/queue25.log; }
declare -A SPEC=([Ge]=Ge.yaml [GaAs]=yieldcal_GaAs.yaml [C]=yieldcal_C.yaml [CdTe]=yieldcal_CdTe.yaml)
declare -A PKG=([Ge]=Ge/darkelf_recipe_k8/Ge_darkelf_recipe_k8_lq.mrp.h5 [GaAs]=GaAs/yieldcal/GaAs_yieldcal_lq.mrp.h5 [C]=C/yieldcal/C_yieldcal_lq.mrp.h5 [CdTe]=CdTe/yieldcal/CdTe_yieldcal_lq.mrp.h5)
for m in Ge GaAs C CdTe; do
  if [ ! -f ~/work/dmchain/${PKG[$m]} ]; then
    log "$m package start"
    (cd $R/src && python -m dmchain run ../specs/${SPEC[$m]} --only structure,response,package,large_q >> ~/work/q25_$m.log 2>&1) \
      && log "$m package done" || log "$m package FAILED (see ~/work/q25_$m.log)"
  fi
  if [ ! -f ~/work/yield_univ/${m}_dosx.npz ]; then
    (cd $R/src/analysis && mpiexec --allow-run-as-root -n 2 gpaw python yield_dos_ext.py $m >> ~/work/q25_dos.log 2>&1) \
      && log "$m DOS done" || log "$m DOS FAILED (see ~/work/q25_dos.log)"
  fi
done
for m in Si Ge GaAs C CdTe; do
  if [ ! -f $R/data/benchmarks/ii_$m.json ]; then
    (cd $R/src/analysis && mpiexec --allow-run-as-root -n 2 gpaw python ii_material.py bands $m 20 >> ~/work/q25_ii.log 2>&1 \
      && python ii_material.py phase $m 20 >> ~/work/q25_ii.log 2>&1) && log "$m momentum-conserving factor done: $(grep "^$m thresholds" ~/work/q25_ii.log | tail -1)" \
      || log "$m momentum-conserving factor FAILED (see ~/work/q25_ii.log)"
  fi
done
until [ -f ~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5 ] && [ -f ~/work/yield_univ/Si_dosx.npz ]; do
  grep -q "queue 23 finished" ~/work/queue23.log 2>/dev/null && break; sleep 120; done
log "round-7 fit start"
(cd $R/src/analysis && python yield_fit_v7.py >> ~/work/q25_fit.log 2>&1) && log "round-7 fit done" || log "round-7 fit FAILED (see ~/work/q25_fit.log)"
log "queue 25 finished"
