#!/bin/bash
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
# Queue 60 (2026-11-30): Yambo K8 nb100 Sigma with the exchange cutoff EXXRLvcs = 80 Ry (EXXG=80). The default (all 57815 density
# G-vectors) sets a ~5 MB/state FFT box in the Fock step and K8 needs 65 k x 38 bands of them -> OOM at any rank count. Validated at
# K4: d(CB-VB) -0.0739 (EXXG=80) vs -0.0734 eV (default); single dqp within 1.2 meV. Screening reused from the uncapped job.
# Then the GW+SOC verdict on gs_k8_e100.gpw, K6 with the same cap (consistent series), and queue 51 (GPAW F6/F8) resumes.
# On a failure it pauses itself (no relaunch loop) and leaves 51 paused.
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue60.log; }
fail(){ log "$1 FAILED -> queue 60 paused"; echo "60 # paused by itself after a failure: $1" >> scripts/queue/paused.txt; exit 1; }
grep -q "^51 " scripts/queue/paused.txt || echo "51 # paused by queue 60 (Yambo K8, memory)" >> scripts/queue/paused.txt
pkill -f run_queue51.sh; pkill -f gw_run.py
M=$R/dft/SrSn2As2/runs/yambo
for K in 8 6; do
  J=$M/yambo_k${K}_nb100_fft80_exx80.json
  if [ ! -f $J ]; then
    log "Yambo K=$K nb100 EXXG=80 start"
    K=$K NP=4 NBND=100 FFTG=80 EXXG=80 python $R/dft/SrSn2As2/yambo_gw.py >> $DMT_WORK/yambo_k${K}_exx80.log 2>&1 || fail "Yambo K=$K EXXG=80"
    log "Yambo K=$K done: $(grep -h 'scalar PBE gap' $DMT_WORK/yambo_k${K}_exx80.log | tail -1)"
  fi
  S=$DMT_WORK/gw_yambosoc; mkdir -p $S; cd $S
  [ -e gs_k${K}_e100.gpw ] || ln -s $DMT_WORK/gw/gs_k${K}_e100.gpw .
  if [ ! -f soc_yambo_k${K}_nb100_fft80_exx80.json ]; then
    log "SOC step K=$K start"
    K=$K ECUT_GW=100 EXTRAP=0 PPA=1 YAMBO_JSON=$J python $R/dft/SrSn2As2/gw_run.py >> $DMT_WORK/yambo_k${K}_exx80_soc.log 2>&1 || fail "SOC K=$K"
    log "SOC K=$K: $(grep -h 'gw+SOC' $DMT_WORK/yambo_k${K}_exx80_soc.log | tail -1)"
  fi
  cp -f soc_yambo_k${K}_nb100_fft80_exx80.json $M/; cd $R
done
sed -i '/^51 /d; /^59 /d' scripts/queue/paused.txt; log "queue 51 unpaused"; bash scripts/queue/resume_all.sh >/dev/null
log "queue 60 finished"
