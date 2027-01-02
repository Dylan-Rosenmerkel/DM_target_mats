#!/bin/bash
# Queue 69 (2026-12-11, user: "start the GW correction for the bulk band edges"): G0W0@PBE quasiparticle shifts dEv, dEc of
# the bulk band edges (research/interfaces/dft/yambo_edge_shift.py), to correct the PBE vacuum-aligned edges of queue 67.
# Si first (validation: QP gap vs the literature G0W0@PBE ~1.1-1.2 eV), then the tetradymites. Ge / InAs / SnTe are skipped
# (PBE gap closed/inverted: G0W0@PBE not meaningful; need an HSE start). Runs on 2 ranks next to queue 67.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue69.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
for m in Si Bi2Se3 Bi2Te3 Sb2Te3; do
  ls $DMT_WORK/interfaces/gw/$m/*/gw_edges.json >/dev/null 2>&1 && continue
  log "$m: G0W0 band-edge shifts"
  nice -n 5 python research/interfaces/dft/yambo_edge_shift.py --mat $m --np 2 >> $DMT_WORK/queue69_$m.log 2>&1 \
    && log "$m done: $(python -c "import json;r=json.load(open('research/interfaces/results/dft_gw_edges.json'))['$m'];print('dEv %+.3f dEc %+.3f gap PBE/QP %.3f/%.3f'%(r['dEv'],r['dEc'],r['gap_pbe'],r['gap_qp']))")" \
    || log "$m FAILED (see queue69_$m.log)"
done
log "queue 69 finished"
