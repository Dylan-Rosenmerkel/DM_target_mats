#!/bin/bash
# Queue 50 (2026-11-28): EXX k-convergence at K=8 for the SrSn2As2 GW verdict (dft/SrSn2As2/exx_kconv.py, 400 eV, 30 bands).
# K=8 was OOM-killed twice at ~6 GB/rank on 2 ranks while C4 (queue 20) and the ZrTe5 relax (queue 22) shared memory, so it waits for
# both and then runs alone. K=4, 6 are already in exx_kconv_e400_nb30.json (+0.795, +0.326 eV). Log: ~/work/queue50.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; W=$DMT_WORK/gw; M=$R/dft/SrSn2As2/runs/gw
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue50.log; }
mkdir -p $W && cd $W
cp -n $M/exx_kconv*.json $W/ 2>/dev/null
# 2026-11-29 00:25: ZrTe5 relax needs ~50 min per BFGS step (10+ h): run now at 300 eV / 28 bands (~(300/400)^1.5 of the memory)
# alongside it instead of waiting; K=4, 6 at the same settings check the cutoff (500 vs 400 eV changed d by 0.002 eV)
for q in; do until tail -n1 $DMT_WORK/queue$q.log 2>/dev/null | grep -q "queue $q finished"; do sleep 300; done; done
if ! grep -q '"8"' $W/exx_kconv_e300_nb28.json 2>/dev/null; then
  log "EXX K=8 start"
  KS="4 6 8" ECUT_GS=300 NB=28 mpiexec --allow-run-as-root -n 2 gpaw python $R/dft/SrSn2As2/exx_kconv.py >> $W/exx_kconv3.log 2>&1 \
    && log "EXX K=8 done: $(grep -h 'K=8' $W/exx_kconv3.log)" || log "EXX K=8 FAILED (see $W/exx_kconv3.log)"
  cp -u $W/exx_kconv*.json $M/ 2>/dev/null
fi
log "queue 50 finished"
