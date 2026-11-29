#!/bin/bash
# 2026-11-29: Yambo GW (queue 52) next to GPAW GW (queue 51) runs out of memory (two container restarts, signal 9). Sequence them:
# Queue 53 (relaunched by resume_all after a reset). 1) let GPAW P6 finish (queue 52 paused meanwhile), 2) pause queue 51, 3) Yambo K8 + K6 alone, 4) unpause 51 (P8, F6, F8). Idempotent; rerun after a reset.
cd /home/user/DM_target_mats
L(){ echo "[$(date -u +%F' '%T)] sequencer: $*" >> ~/work/queue52.log; }
until grep -q '"soc"' ~/work/gw/gw_k6_e100_ppa.json 2>/dev/null; do sleep 60; done
if ! grep -q "^51 " scripts/queue/paused.txt; then
  echo "51 # paused by gw_sequencer.sh while Yambo (queue 52) runs alone (memory)" >> scripts/queue/paused.txt
  pkill -f run_queue51.sh; pkill -f gw_run.py; L "GPAW P6 done; queue 51 paused for Yambo"
fi
sed -i '/^52 /d' scripts/queue/paused.txt
for K in 8 6 4; do
  until [ -f dft/SrSn2As2/runs/yambo/yambo_k${K}_nb200.json ]; do
    if ! pgrep -f run_queue52.sh >/dev/null; then echo "[$(date -u +%F' '%T)] relaunch by sequencer (K$K)" >> ~/work/queue52.log; bash scripts/queue/resume_all.sh >/dev/null; fi
    sleep 120
    tail -n1 ~/work/queue52.log | grep -q "queue 52 finished" && [ ! -f dft/SrSn2As2/runs/yambo/yambo_k${K}_nb200.json ] && sed -i '$ s/queue 52 finished/queue 52 stopped (sequencer retries)/' ~/work/queue52.log
  done
done
sed -i '/^51 /d' scripts/queue/paused.txt; L "Yambo K6/K8 done; queue 51 unpaused"; bash scripts/queue/resume_all.sh >/dev/null
echo "[$(date -u +%F' '%T)] queue 53 finished" >> ~/work/queue53.log
