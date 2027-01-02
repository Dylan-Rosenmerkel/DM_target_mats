#!/bin/bash
# Queue 70 (2026-12-11): convergence of the absolute G0W0 edge shifts (queue 69). Absolute QP shifts converge more slowly
# than gaps: rerun Si with 2x bands and a 12 Ry screening cutoff, then 8^3 k. Waits for queue 69.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue70.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue69.log 2>/dev/null | grep -q "queue 69 finished"; do sleep 120; done
# HSE06 bulk edge shifts (added 2026-12-12; user: "keep thinking about other ways to improve the calculations"): PBE closes
# the InAs and Ge gaps, so G0W0@PBE is not usable there, and InAs is the one candidate passing the reverse-bias screen.
# Si is the common reference (offsets use dEv(X) - dEv(Si), both HSE). k6/q6 production; k6/q3 shows the q-grid error.
H=$DMT_WORK/interfaces/hse
for m in Si InAs Ge; do
  [ -f $H/$m/k6_q6/hse_edges.json ] && continue
  log "$m: HSE06 edge shift"
  nice -n 5 python research/interfaces/dft/hybrid_edge_shift.py --mat $m --k 6 --nq 6 --np 2 >> $DMT_WORK/queue70_hse.log 2>&1 \
    && log "$m HSE done: $(python -c "import json;r=json.load(open('$H/$m/k6_q6/hse_edges.json'));print('dEv %+.3f dEc %+.3f gap PBE/HSE %.3f/%.3f'%(r['dEv'],r['dEc'],r['pbe_gap'],r['hse_gap']))")" \
    || log "$m HSE FAILED"
done
for m in Si InAs; do
  [ -f $DMT_WORK/interfaces/hse_conv/$m/k6_q3/hse_edges.json ] && continue
  nice -n 5 python research/interfaces/dft/hybrid_edge_shift.py --mat $m --k 6 --nq 3 --np 2 --work $DMT_WORK/interfaces/hse_conv \
    --results $DMT_WORK/interfaces/hse_conv/k6_q3.json >> $DMT_WORK/queue70_hse.log 2>&1 && log "$m HSE k6/q3 check done" || log "$m HSE k6/q3 FAILED"
done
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
