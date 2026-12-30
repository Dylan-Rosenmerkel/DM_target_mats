#!/bin/bash
# Queue 55 (2026-11-29): Yambo K8 at 200 bands OOMs even with FFTGvecs=80 Ry (valence states are replicated on every rank: ~0.7 MB per
# state, >14 GB on 4 ranks). Consistent 100-band series K4, K6, K8 (BG terminator; 300->200 bands changed the K4 differential by 0.007 eV),
# run alone: waits for GPAW P8 (queue 51), pauses 51 (F6, F8), runs Yambo on 4 ranks, unpauses 51. Relaunched by resume_all.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue55.log; }
until grep -q '"soc"' $DMT_WORK/gw/gw_k8_e100_ppa.json 2>/dev/null; do sleep 120; done
if ! grep -q "^51 " scripts/queue/paused.txt; then
  echo "51 # paused by queue 55 while the 100-band Yambo series runs alone (memory)" >> scripts/queue/paused.txt
  pkill -f run_queue51.sh; pkill -f gw_run.py; log "GPAW P8 done; queue 51 paused"
fi
for K in 4 6 8; do
  [ -f $R/dft/SrSn2As2/runs/yambo/yambo_k${K}_nb100_fft80.json ] && continue
  log "Yambo K=$K nb100 start"
  K=$K NP=4 NBND=100 FFTG=80 python $R/dft/SrSn2As2/yambo_gw.py >> $DMT_WORK/yambo_k${K}_nb100.log 2>&1 \
    && log "Yambo K=$K nb100 done: $(grep -h 'scalar PBE gap' $DMT_WORK/yambo_k${K}_nb100.log | tail -1)" || log "Yambo K=$K nb100 FAILED (see $DMT_WORK/yambo_k${K}_nb100.log)"
done
sed -i '/^51 /d' scripts/queue/paused.txt; log "queue 51 unpaused"; bash scripts/queue/resume_all.sh >/dev/null
log "queue 55 finished"
