#!/bin/bash
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
# Queue 59 (2026-11-30): Yambo K8 nb100 finished all 65 screening q-points (ndb.pp fragments) but was OOM-killed at the start of
# the self-energy (4 ranks x 3.6 GB > the ~14.5 GB container limit), even alone. Rerun on 3 ranks (replicated data counted 3x,
# band share per rank 1/3): the screening is read back from ndb.pp, only Sigma runs. Then the GW+SOC verdict (gw_run.py
# YAMBO_JSON mode on gs_k8_e100.gpw), mirrored to dft/SrSn2As2/runs/yambo/. Queue 51 (GPAW F6/F8) stays paused until done.
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue59.log; }
grep -q "^51 " scripts/queue/paused.txt || echo "51 # paused by queue 59 (Yambo K8 self-energy, memory)" >> scripts/queue/paused.txt
pkill -f run_queue51.sh; pkill -f gw_run.py
Y=$DMT_WORK/yambo/k8
sed -i 's/^X_and_IO_CPU=.*/X_and_IO_CPU= "1 1 1 3 1"/; s/^DIP_CPU=.*/DIP_CPU= "1 3 1"/; s/^SE_CPU=.*/SE_CPU= "1 1 3"/' $Y/gw_nb100_fft80.in
J=$R/dft/SrSn2As2/runs/yambo/yambo_k8_nb100_fft80.json
if [ ! -f $J ]; then
  log "Yambo K=8 nb100 self-energy on 3 ranks start"
  K=8 NP=3 NBND=100 FFTG=80 python $R/dft/SrSn2As2/yambo_gw.py >> $DMT_WORK/yambo_k8_nb100.log 2>&1 \
    && log "Yambo K=8 nb100 done: $(grep -h 'scalar PBE gap' $DMT_WORK/yambo_k8_nb100.log | tail -1)" || { log "Yambo K=8 nb100 FAILED (see $DMT_WORK/yambo_k8_nb100.log)"; exit 1; }
fi
S=$DMT_WORK/gw_yambosoc; mkdir -p $S; cd $S
[ -e gs_k8_e100.gpw ] || ln -s $DMT_WORK/gw/gs_k8_e100.gpw .
if [ ! -f soc_yambo_k8_nb100_fft80.json ]; then
  log "SOC step K8 start"
  K=8 ECUT_GW=100 EXTRAP=0 PPA=1 YAMBO_JSON=$J python $R/dft/SrSn2As2/gw_run.py >> $DMT_WORK/yambo_k8_soc.log 2>&1 \
    && log "SOC K8: $(grep -h 'gw+SOC' $DMT_WORK/yambo_k8_soc.log | tail -1)" || log "SOC step K8 FAILED (see $DMT_WORK/yambo_k8_soc.log)"
fi
cp -f soc_yambo_k8_nb100_fft80.json $R/dft/SrSn2As2/runs/yambo/ 2>/dev/null
cd $R; sed -i '/^51 /d' scripts/queue/paused.txt; log "queue 51 unpaused"; bash scripts/queue/resume_all.sh >/dev/null
log "queue 59 finished"
