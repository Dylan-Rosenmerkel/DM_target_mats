#!/bin/bash
# Queue 4 (2026-10-27): R2 zero-point + thermal lattice expansion (MACE-MATPES-r2SCAN QHA), then R1/R4 steps as they are added.
# Resumable: materials with an existing data/benchmarks/thermal_lattice_<M>.json are skipped. Log ~/work/queue4.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
R=$DMT_REPO; L=$DMT_WORK/queue4.log
export MAMBA_ROOT_PREFIX=$DMT_OPT/mamba/root OMP_NUM_THREADS=4
log() { echo "$(date -u +%m-%d_%H:%M) $*" >> $L; }
cd $R; log "queue4 start"
for m in Si GaAs Ge SrCd2Sb2 SrSn2As2; do
  [ -f data/benchmarks/thermal_lattice_$m.json ] && python -c "import json,sys; sys.exit(0 if json.load(open('data/benchmarks/thermal_lattice_$m.json'))['grid'][0]['Fvib'][0]>0.01 else 1)" && continue
  log "R2 $m start"; $DMT_OPT/mamba/micromamba run -n mlip python src/dftkit/thermal_lattice.py $m > $DMT_WORK/r2_$m.log 2>&1; log "R2 $m end $?"
done
log "QUEUE4_R2_DONE"
