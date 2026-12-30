#!/bin/bash
# Queue 54 (2026-11-29): Yambo K8 needs a smaller FFT box (default = all 57815 density G-vectors -> ~18 GB on 4 ranks, OOM).
# FFTGvecs = 80 Ry, validated first at K4 against the default-FFT K4 run of queue 52 (same 200 bands). Waits for queue 52.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue54.log; }
until tail -n1 $DMT_WORK/queue52.log 2>/dev/null | grep -q "queue 52 finished"; do sleep 120; done
for K in 4 8; do
  [ -f $R/dft/SrSn2As2/runs/yambo/yambo_k${K}_nb200_fft80.json ] && continue
  log "Yambo K=$K FFTG=80 start"
  K=$K NP=4 FFTG=80 python $R/dft/SrSn2As2/yambo_gw.py >> $DMT_WORK/yambo_k${K}_fft.log 2>&1 \
    && log "Yambo K=$K FFTG=80 done: $(grep -h 'scalar PBE gap' $DMT_WORK/yambo_k${K}_fft.log | tail -1)" || log "Yambo K=$K FFTG=80 FAILED (see $DMT_WORK/yambo_k${K}_fft.log)"
done
log "queue 54 finished"
