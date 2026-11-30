#!/bin/bash
# Queue 22 (2026-11-25): ZrTe5 through the full chain (specs/ZrTe5_newmaterial.yaml) as a new pipeline test material. Starts once the
# first GW answer exists (queue 20 stage A done or failed, or queue 20 finished), then shares the machine at low priority with 2 cores.
# dmchain stages are hash-cached and autorelax resumes from its files, so a reset only loses the step in progress.
# Relaunched by scripts/queue/resume_all.sh. Log: ~/work/queue22.log (chain output ~/work/zrte5_chain.log)
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue22.log; }
# 2026-11-28: first attempt failed (dftd4 not installed; now in setup_env.sh) and its relax shared memory with GW stage B (OOM-killed);
# rerun only after queue 20 has finished
# 2026-11-28 20:55: C4 (1 rank, ~3.7 GB) and the ZrTe5 relax (~2.3 GB) fit together; only the GW stages B/C needed the whole machine
# until tail -n1 ~/work/queue20.log 2>/dev/null | grep -q "queue 20 finished"; do sleep 120; done
log "ZrTe5 chain start"
cd $R/src && nice -n 10 python -m dmchain run ../specs/ZrTe5_newmaterial.yaml >> $DMT_WORK/zrte5_chain.log 2>&1 \
  && log "ZrTe5 chain done" || log "ZrTe5 chain FAILED (see $DMT_WORK/zrte5_chain.log)"
log "queue 22 finished"
