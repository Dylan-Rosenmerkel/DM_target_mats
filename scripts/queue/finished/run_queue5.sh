#!/bin/bash
# Queue 5 (2026-10-28): yield model round 2 + DFT-limit checks + new-material end-to-end test. Resumable (done markers in ~/work/q5).
# 1 extended DOS (yield_dos_ext.py; waits if already running)  2 yield refit (const vs rk, LOO)  3 SOC joint-DOS estimate (SrCd2Sb2)
# 4 GaAs as a "new material" through the full one-command chain.  Log: ~/work/queue5.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
set -u
R=$DMT_REPO; Q=$DMT_WORK/q5; mkdir -p $Q; export OMP_NUM_THREADS=1
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue5.log; }
step(){ local n=$1; shift; [ -f $Q/$n.done ] && { log "$n already done"; return 0; }; log "$n start"; if "$@" >> $DMT_WORK/queue5_$n.log 2>&1; then touch $Q/$n.done; log "$n done"; else log "$n FAILED (see $DMT_WORK/queue5_$n.log)"; fi; }
while pgrep -f "^gpaw python yield_dos_ext.py|python3? .*yield_dos_ext.py" > /dev/null; do sleep 30; done
cd $R/src/analysis
step dos mpiexec --allow-run-as-root -n 4 gpaw python yield_dos_ext.py
python yield_fit_v2.py >> $DMT_WORK/queue5_fit.log 2>&1 && touch $Q/fit.done && log "fit done" &
FIT=$!
step socjdos mpiexec --allow-run-as-root -n 3 gpaw python soc_jdos.py
cd $R/src
step gaas_newmat python -m dmchain run ../specs/GaAs_newmaterial.yaml
wait $FIT
log "queue 5 finished"
