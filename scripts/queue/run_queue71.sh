#!/bin/bash
# Queue 71 (2026-12-11, user: "queue the (Bi,Sb)2Te3 alloys" + "add a bunch of things to the queue that you think will be
# useful"). Starts after queue 68 (same 4 cores):
#  1. (Bi1-ySby)2Te3 virtual-crystal slabs, y = 0.75, 0.90, 0.50, 0.25 (4 QL, unrelaxed): Ev_vac(y) for the reverse-bias
#     window (n-type near y~0.9 with Ec(X) above Ev(Si)).
#  2. Bi2Se3 6-QL slab: thickness convergence of the 4-QL absolute edge.
#  3. G0W0 edge shift for BST0.75 (after queue 70): tests the linear interpolation of dEv between Bi2Te3 and Sb2Te3.
#  4. explicit Sb2Te3 | Si(111)-H interface at fixed gap (no relaxation): the interface dipole for the marginal case.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue71.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue68.log 2>/dev/null | grep -q "queue 68 finished"; do sleep 120; done
cd research/interfaces/dft
IP=$DMT_WORK/interfaces/ip
ev(){ python -c "import json;print(round(json.load(open('$IP/$1/ip.json'))['Ev_vac'],3))"; }
for m in BST0.75 BST0.90 BST0.50 BST0.25; do
  [ -f $IP/$m/ip.json ] && continue
  log "$m slab IP (VCA, no relax)"
  nice -n 5 python qe_slab_ip.py --mat $m --np 4 --no-relax >> $DMT_WORK/queue71_$m.log 2>&1 && log "$m done: Ev_vac $(ev $m)" || log "$m FAILED"
done
if [ ! -f $IP/Bi2Se3_6QL/ip.json ]; then
  log "Bi2Se3 6-QL slab (thickness check)"
  nice -n 5 python qe_slab_ip.py --mat Bi2Se3 --nql 6 --np 4 --no-relax >> $DMT_WORK/queue71_Bi2Se3_6QL.log 2>&1 \
    && log "Bi2Se3_6QL done: Ev_vac $(ev Bi2Se3_6QL) (4 QL: $(ev Bi2Se3))" || log "Bi2Se3_6QL FAILED"
fi
until tail -n1 $DMT_WORK/queue70.log 2>/dev/null | grep -q "queue 70 finished"; do sleep 120; done
if ! ls $DMT_WORK/interfaces/gw/BST0.75/*/gw_edges.json >/dev/null 2>&1; then
  log "BST0.75 G0W0 edge shifts"
  nice -n 5 python yambo_edge_shift.py --mat BST0.75 --np 4 >> $DMT_WORK/queue71_gw.log 2>&1 && log "BST0.75 GW done" || log "BST0.75 GW FAILED"
fi
W=$DMT_WORK/interfaces/vdw
if [ ! -f $W/Sb2Te3/dipole.json ]; then
  G=$(python -c "import json;print(round(json.load(open('$W/Bi2Se3/dipole.json'))['gap_H_to_X_A']+0.2,2))" 2>/dev/null || echo 2.9)
  log "Sb2Te3 | Si(111)-H interface --gap $G"
  nice -n 5 python qe_vdw_interface.py --mat Sb2Te3 --work $W --np 4 --gap $G >> $DMT_WORK/queue71_Sb2Te3.log 2>&1 \
    && log "Sb2Te3 done: D = $(python -c "import json;print(round(json.load(open('$W/Sb2Te3/dipole.json'))['dipole_D_eV'],3))") eV" \
    || log "Sb2Te3 interface FAILED"
fi
log "queue 71 finished"
