#!/bin/bash
# Queue 64 (2026-12-02, user: "run the cascade evaluation as soon as it finishes and then restart the DFT work"):
# waits for queue 63 (Si EPW hot-carrier self-energy), runs the no-fit Si cascade (src/analysis/eph_si.py eval_epw ->
# data/benchmarks/eph_si_epw.json), then (user 22:45 UTC: "run the 24^3 convergence before ZrTe5") the Si phonon-assisted absorption
# at 24^3 fine k and q, 135 K then 300 K (user 23:30 UTC), on 4 cores (~12 h each) in 16 q chunks (~45 min each: survives container resets), then un-pauses queue 22 (ZrTe5 new-material chain) so resume_all relaunches it.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue64.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
until tail -n1 $DMT_WORK/queue63.log 2>/dev/null | grep -q "queue 63 finished"; do sleep 60; done
cd $DMT_REPO
if [ ! -s data/benchmarks/eph_si_epw.json ] || [ data/benchmarks/eph_si_epw.json -ot $DMT_WORK/epw/Si_hot/epw2.done ]; then
  if [ -f $DMT_WORK/epw/Si_hot/epw2.done ]; then
    log "cascade evaluation with EPW rates"
    python src/analysis/eph_si.py eval_epw >> $L 2>&1 && log "eval_epw done" || log "eval_epw FAILED"
  else log "queue 63 ended without epw2.done: skipping eval_epw"; fi
fi
if [ ! -f $DMT_WORK/epw/Si/epw2_T300_k24_q24.done ]; then
  log "Si absorption convergence: 24^3 k and q, 135 K then 300 K, 4 cores"
  NKF=24 NQF=24 TEMPS="135 300" QCHUNKS=16 nice -n 5 bash dft/Si_epw/run_si_epw.sh 4 >> $L 2>&1 && log "24^3 absorption done" || log "24^3 absorption FAILED"
  python src/analysis/si_epw_absorption_check.py >> $L 2>&1
fi
sed -i '/by the user/!{/^22 /d}' scripts/queue/paused.txt && log "queue 22 (ZrTe5) un-paused"
bash scripts/queue/resume_all.sh >/dev/null 2>&1
log "queue 64 finished"
