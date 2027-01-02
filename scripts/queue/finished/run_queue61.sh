#!/bin/bash
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
# Queue 61 (2026-11-30): Yambo Sigma with EXXRLvcs = VXCRLvcs = 80 Ry. K4 tests (alone, Sigma recomputed): EXX cap alone changes
# d(CB-VB) by 0.4 meV but does not cut memory (4.7 GB peak); the VXC cap halves it (2.2 GB) but shifts d by +13 meV. That shift is
# a property of the Gamma states and the density, so it should be K-independent: K6 with both caps tests the K4-derived per-band
# correction against the uncapped K6 (-0.100 eV); K8 with both caps is then corrected the same way. Runs alone (51 stays paused);
# pauses itself on a failure.
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue61.log; }
fail(){ log "$1 FAILED -> queue 61 paused"; echo "61 # paused by itself after a failure: $1" >> scripts/queue/paused.txt; exit 1; }
grep -q "^51 " scripts/queue/paused.txt || echo "51 # paused by queue 61 (Yambo, memory)" >> scripts/queue/paused.txt
pkill -f run_queue51.sh; pkill -f gw_run.py
for K in 6 8; do
  [ -f $R/dft/SrSn2As2/runs/yambo/yambo_k${K}_nb100_fft80_exx80_vxc80.json ] && continue
  log "Yambo K=$K EXXG=80 VXCG=80 start"
  K=$K NP=4 NBND=100 FFTG=80 EXXG=80 VXCG=80 python $R/dft/SrSn2As2/yambo_gw.py >> $DMT_WORK/yambo_k${K}_exx80_vxc80.log 2>&1 || fail "Yambo K=$K caps"
  log "Yambo K=$K done: $(grep -h 'scalar PBE gap' $DMT_WORK/yambo_k${K}_exx80_vxc80.log | tail -1)"
done
log "queue 61 finished (51 left paused for the SOC step)"
