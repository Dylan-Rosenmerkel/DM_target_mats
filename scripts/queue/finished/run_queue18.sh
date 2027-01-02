#!/bin/bash
# Queue 18 (2026-11-17, user: "rerun the ionization stages and limits for all materials and keep things running").
# Fresh container: workspaces restored from data/dmchain/ (packages, markers); ionization tables and DOS were not saved, so each base run
# redoes ionization -> ccdarksens -> limits (--only, so nothing upstream recomputes). Dense-k variants reuse their base material's
# ionization (as in the original runs) and redo ccdarksens -> limits. Four lanes in parallel; then the SrSn2As2 HSE06 parity run.
# Every step is skipped when its marker ~/work/q18/<label>.done exists (resume_all.sh relaunches the queue). Log: ~/work/queue18.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; Q=$DMT_WORK/q18; mkdir -p $Q; cd $R/src
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue18.log; }
restore(){ [ -d $DMT_WORK/dmchain/$1 ] || { mkdir -p $DMT_WORK/dmchain/$1 && cp -a $R/data/dmchain/$1/. $DMT_WORK/dmchain/$1/; }; }
base(){  # label spec workspace
  [ -f $Q/$1.done ] && return 0; restore $3; log "$1 start (ionization, ccdarksens, limits)"
  if python -m dmchain run ../specs/$2.yaml --only ionization,ccdarksens,limits --force ionization,ccdarksens,limits >> $Q/$1.log 2>&1
  then touch $Q/$1.done; log "$1 done"; else log "$1 FAILED"; return 1; fi; }
variant(){  # label spec workspace base_workspace
  [ -f $Q/$1.done ] && return 0; restore $3
  cp $DMT_WORK/dmchain/$4/ionization*.csv $DMT_WORK/dmchain/$4/ionization.json $DMT_WORK/dmchain/$3/ 2>/dev/null
  cp $DMT_WORK/dmchain/$4/.done_ionization.json $DMT_WORK/dmchain/$3/ 2>/dev/null; log "$1 start (ccdarksens, limits; ionization from $4)"
  if python -m dmchain run ../specs/$2.yaml --only ccdarksens,limits --force ccdarksens,limits >> $Q/$1.log 2>&1
  then touch $Q/$1.done; log "$1 done"; else log "$1 FAILED"; return 1; fi; }
( base SrSn2As2 SrSn2As2_newmaterial SrSn2As2/newmat && for v in kp wan wan03; do variant SrSn2As2_$v SrSn2As2_densek_$v SrSn2As2/densek_$v SrSn2As2/newmat; done ) &
( base SrSn2Sb2 SrSn2Sb2_newmaterial SrSn2Sb2/newmat && variant SrSn2Sb2_kp SrSn2Sb2_densek_kp SrSn2Sb2/densek_kp SrSn2Sb2/newmat ) &
( base SrCd2Sb2 SrCd2Sb2_ecut100_k886_soc SrCd2Sb2/tb09_k886_r2z_ecut100_soc ) &
( base GaAs GaAs_newmaterial GaAs/newmat; base SrCd2As2 SrCd2As2_newmaterial SrCd2As2/newmat ) &
wait
if [ ! -f $Q/hse06.done ] && [ ! -f $Q/hse06.skip ]; then log "HSE06 parity (SrSn2As2, 4^3, 400 eV) start"; mkdir -p $DMT_WORK/z2; cd $DMT_WORK/z2
  ECUT=400 mpiexec --allow-run-as-root -n 4 gpaw python $R/dft/SrSn2As2/z2_parity.py hse06 srsn2as2 4 >> hse06.log 2>&1 \
    && { touch $Q/hse06.done; log "HSE06 done: $(grep -o '"nu0": [01]' z2_srsn2as2_hse06_k4.json)"; } || log "HSE06 FAILED"; fi
log "queue 18 finished"
