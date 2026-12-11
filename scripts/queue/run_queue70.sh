#!/bin/bash
# Queue 70 (2026-12-11): convergence of the absolute G0W0 edge shifts (queue 69). Absolute QP shifts converge more slowly
# than gaps: rerun Si with 2x bands and a 12 Ry screening cutoff, then 8^3 k. Waits for queue 69.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue70.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue69.log 2>/dev/null | grep -q "queue 69 finished"; do sleep 120; done
ls $DMT_WORK/interfaces/gw/SnTe/*/gw_edges.json >/dev/null 2>&1 || { log "SnTe: G0W0 band-edge shifts"; nice -n 5 python research/interfaces/dft/yambo_edge_shift.py --mat SnTe --np 4 >> $DMT_WORK/queue70_SnTe.log 2>&1 && log "SnTe done" || log "SnTe FAILED"; }
for args in "--nbnd 300 --xcut 12" "--k 8 --nbnd 300 --xcut 12"; do
  tag=$(echo $args | tr -d ' -'); r=$DMT_WORK/interfaces/gw_conv/$tag.json
  [ -f $r ] && continue
  log "Si $args"
  nice -n 5 python research/interfaces/dft/yambo_edge_shift.py --mat Si --np 4 $args --work $DMT_WORK/interfaces/gw_conv --results $r >> $DMT_WORK/queue70.log 2>&1 \
    && log "Si $args done: $(python -c "import json;r=json.load(open('$r'))['Si'];print('dEv %+.3f dEc %+.3f gap %.3f'%(r['dEv'],r['dEc'],r['gap_qp']))")" \
    || log "Si $args FAILED"
done
log "queue 70 finished"
