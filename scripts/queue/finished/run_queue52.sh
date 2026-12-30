#!/bin/bash
# Queue 52 (2026-11-29, user: "do both of these and compare"): QE + Yambo G0W0 (PPA, RIM, BG terminator) for the SrSn2As2 Gamma ordering
# on K = 4, 6, 8 (dft/SrSn2As2/yambo_gw.py), cross-checking the GPAW runs of queue 51. 4 MPI ranks when queue 53 has paused GPAW (2 if both run). Steps resume.
# Log: ~/work/queue52.log; results: dft/SrSn2As2/runs/yambo/yambo_k{K}.json
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue52.log; }
[ -x $DMT_OPT/yambo_src/yambo-5.2.4-sio/bin/yambo ] || { log "yambo not built (scripts/setup_env.sh)"; log "queue 52 finished"; exit; }
for K in 8 6 4; do   # 200 bands (300 needed 8.7 GB/rank at K6); K4 also has a 300-band run (band check)
  [ -f $R/dft/SrSn2As2/runs/yambo/yambo_k${K}_nb200.json ] && continue
  log "Yambo K=$K start"
  K=$K NP=${YNP:-4} python $R/dft/SrSn2As2/yambo_gw.py >> $DMT_WORK/yambo_k$K.log 2>&1 \
    && log "Yambo K=$K done: $(grep -h 'scalar PBE gap' $DMT_WORK/yambo_k$K.log | tail -1)" || log "Yambo K=$K FAILED (see $DMT_WORK/yambo_k$K.log)"
done
log "queue 52 finished"
