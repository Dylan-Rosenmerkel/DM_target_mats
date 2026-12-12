#!/bin/bash
# Queue 73 (2026-12-12, user: "Also work in other geometries"). After queue 71 (same 4 cores).
#  1. Interface registry scan, Bi2Se3 | Si(111)-H: bottom Se on top of H (reg0, the queue-68 starting registry) and over the two
#     hollow sites (reg1, reg2), all at the D3-relaxed H...Se distance from queue 68 and without relaxation, so the spread of
#     the interface dipole D measures its registry dependence (real vdW films are incommensurate: all registries average).
#  2. Ge(001)-H 2x1 slab (relaxed): with Si(001)-H (queue 72), the Ge-Si offset from (001) slabs vs (111) slabs checks that
#     the natural offset does not depend on the surface used.
#  3. Explicit Sb2Te3 | Si(111)-H interface at fixed gap (moved here from queue 71; 170 atoms).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue73.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue71.log 2>/dev/null | grep -q "queue 71 finished"; do sleep 120; done
cd research/interfaces/dft
W=$DMT_WORK/interfaces/vdw
D(){ python -c "import json;print(round(json.load(open('$W/$1/dipole.json'))['dipole_D_eV'],3))"; }
G=$(python -c "import json;print(round(json.load(open('$W/Bi2Se3/dipole.json'))['gap_H_to_X_A'],3))" 2>/dev/null)
if [ -n "$G" ]; then
  for r in "reg0 0 0" "reg1 0.333333 0.666667" "reg2 0.666667 0.333333"; do
    set -- $r
    [ -f $W/Bi2Se3_$1/dipole.json ] && continue
    log "Bi2Se3 | Si(111)-H registry $1 (shift $2 $3, gap $G)"
    nice -n 5 python qe_vdw_interface.py --mat Bi2Se3 --work $W --np 4 --gap $G --shift $2 $3 --label $1 >> $DMT_WORK/queue73_Bi2Se3_$1.log 2>&1 \
      && log "Bi2Se3_$1 done: D = $(D Bi2Se3_$1) eV (relaxed: $(D Bi2Se3) eV)" || log "Bi2Se3_$1 FAILED"
  done
else
  log "registry scan skipped: no relaxed Bi2Se3 interface (queue 68)"
fi
IP=$DMT_WORK/interfaces/ip
if [ ! -f $IP/Ge_001/ip.json ]; then
  log "Ge(001)-H 2x1 slab (relax)"
  nice -n 5 python qe_slab_ip.py --mat Ge --surface 001 --work $IP --np 4 >> $DMT_WORK/queue73_Ge_001.log 2>&1 \
    && log "Ge_001 done: Ev_vac $(python -c "import json;a=json.load(open('$IP/Ge_001/ip.json'));b=json.load(open('$IP/Si_001/ip.json'));c=json.load(open('$IP/Ge/ip.json'));d=json.load(open('$IP/Si/ip.json'));print('%.3f; Ge-Si (001) %.3f vs (111) %.3f'%(a['Ev_vac'],a['Ev_vac']-b['Ev_vac'],c['Ev_vac']-d['Ev_vac']))")" \
    || log "Ge_001 FAILED"
fi
if [ ! -f $W/Sb2Te3/dipole.json ]; then
  G2=$(python -c "import json;print(round(json.load(open('$W/Bi2Se3/dipole.json'))['gap_H_to_X_A']+0.2,2))" 2>/dev/null || echo 2.9)
  log "Sb2Te3 | Si(111)-H interface --gap $G2"
  nice -n 5 python qe_vdw_interface.py --mat Sb2Te3 --work $W --np 4 --gap $G2 >> $DMT_WORK/queue73_Sb2Te3.log 2>&1 \
    && log "Sb2Te3 done: D = $(D Sb2Te3) eV" || log "Sb2Te3 interface FAILED"
fi
log "queue 73 finished"
