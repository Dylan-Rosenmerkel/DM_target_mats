#!/bin/bash
# 2026-11-29: Yambo GW (queue 52) next to GPAW GW (queue 51) runs out of memory (two container restarts, signal 9). Sequence them:
# Queue 53 (relaunched by resume_all after a reset). 1) let GPAW P6 finish (queue 52 paused meanwhile), 2) pause queue 51, 3) Yambo K8 + K6 alone, 4) unpause 51 (P8, F6, F8). Idempotent; rerun after a reset.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
cd $DMT_REPO
L(){ echo "[$(date -u +%F' '%T)] sequencer: $*" >> $DMT_WORK/queue52.log; }
until grep -q '"soc"' $DMT_WORK/gw/gw_k6_e100_ppa.json 2>/dev/null; do sleep 60; done
if ! grep -q "^51 " scripts/queue/paused.txt; then
  echo "51 # paused by gw_sequencer.sh while Yambo (queue 52) runs alone (memory)" >> scripts/queue/paused.txt
  pkill -f run_queue51.sh; pkill -f gw_run.py; L "GPAW P6 done; queue 51 paused for Yambo"
fi
sed -i '/^52 /d' scripts/queue/paused.txt
# Yambo: queue 52 (K6, K4 at 200 bands, default FFT; its K8 attempt exits: needs FFTG) then queue 54 (K4, K8 with FFTG=80)
for q in 52 54; do
  until tail -n1 $DMT_WORK/queue$q.log 2>/dev/null | grep -q "queue $q finished"; do
    pgrep -f run_queue$q.sh >/dev/null || bash scripts/queue/resume_all.sh >/dev/null
    sleep 120
  done
done
sed -i '/^51 /d' scripts/queue/paused.txt; L "Yambo K6/K8 done; queue 51 unpaused"; bash scripts/queue/resume_all.sh >/dev/null
echo "[$(date -u +%F' '%T)] queue 53 finished" >> $DMT_WORK/queue53.log
