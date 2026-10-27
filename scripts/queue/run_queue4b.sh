#!/bin/bash
# Queue 4b: after R2 (QUEUE4_R2_DONE in ~/work/queue4.log): R1 checks, then R4 (r2SCAN-D4). Resumable (dmchain markers, JSON outputs).
R=/home/user/DM_target_mats; L=$HOME/work/queue4.log
export MAMBA_ROOT_PREFIX=$HOME/opt/mamba/root OMP_NUM_THREADS=1
export GPAW_SETUP_PATH=$HOME/opt/gpaw-setups:/usr/local/lib/python3.13/dist-packages/gpaw_data/setups
log() { echo "$(date -u +%m-%d_%H:%M) $*" >> $L; }
until grep -q QUEUE4_R2_DONE $L; do sleep 120; done
cd $R
if [ ! -f data/benchmarks/mlip_lattice_check.json ]; then
  log "R1a MLIP lattice check start"; OMP_NUM_THREADS=4 $HOME/opt/mamba/micromamba run -n mlip python src/analysis/mlip_lattice_check.py > $HOME/work/r1a.log 2>&1; log "R1a end $?"
fi
for s in SrCd2Sb2_mlip SrCd2Sb2_d4 SrSn2As2_d4; do
  log "$s start"; (cd src && python -m dmchain run ../specs/autorelax/$s.yaml --only structure,relax > $HOME/work/autorelax_$s.log 2>&1); log "$s end $?"
done
log "QUEUE4B_DONE"
