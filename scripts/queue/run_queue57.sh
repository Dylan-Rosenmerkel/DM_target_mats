#!/bin/bash
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
# Queue 57 (2026-11-30): Yambo K8 nb100 was OOM-killed at q48/65 (17:49 UTC) when a smoke test ran next to it (Yambo alone needs
# ~12.6 GB of 16). Restart it ALONE: queues 51 (GPAW F6/F8) and 56 (1.5 um PCC rerun) are paused meanwhile. Yambo keeps the 47
# finished q-points as ndb.pp fragments. Afterwards: the CCDarkSens smoke test of the new install scripts, then 56 and 51 resume.
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue57.log; }
for q in 51 56; do
  grep -q "^$q " scripts/queue/paused.txt || echo "$q # paused by queue 57 while Yambo K8 runs alone (memory)" >> scripts/queue/paused.txt
done
pkill -f run_queue51.sh; pkill -f gw_run.py; pkill -f run_queue56.sh; pkill -f pcc_track_mc.py; pkill -f pcc_bi210_mc.py; pkill -f pcc_track_scans.py
sleep 5
if [ ! -f $R/dft/SrSn2As2/runs/yambo/yambo_k8_nb100_fft80.json ]; then
  log "Yambo K=8 nb100 restart"
  K=8 NP=4 NBND=100 FFTG=80 python $R/dft/SrSn2As2/yambo_gw.py >> $DMT_WORK/yambo_k8_nb100.log 2>&1 \
    && log "Yambo K=8 nb100 done: $(grep -h 'scalar PBE gap' $DMT_WORK/yambo_k8_nb100.log | tail -1)" || log "Yambo K=8 nb100 FAILED (see $DMT_WORK/yambo_k8_nb100.log)"
fi
if [ ! -f $DMT_WORK/smoke/ccdarksens.done ]; then
  log "smoke test core pcc ccdarksens start"
  bash scripts/smoke_test.sh core pcc ccdarksens > $DMT_WORK/smoke/smoke_q57.log 2>&1 && touch $DMT_WORK/smoke/ccdarksens.done
  log "smoke test: $(tail -n1 $DMT_WORK/smoke/smoke_q57.log)"
fi
sed -i '/by the user/!{/^56 /d; /^51 /d}' scripts/queue/paused.txt; log "queues 56, 51 unpaused"; bash scripts/queue/resume_all.sh >/dev/null
log "queue 57 finished"
