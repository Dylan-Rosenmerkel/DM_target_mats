#!/bin/bash
# Queue 73 (2026-12-12, user: "Also work in other geometries"). After queue 71 (same 4 cores).
#  1. Interface registry scan, Bi2Se3 | Si(111)-H: bottom Se on top of H (reg0, the queue-68 starting registry) and over the two
#     hollow sites (reg1, reg2), all at the D3-relaxed H...Se distance from queue 68 and without relaxation, so the spread of
#     the interface dipole D measures its registry dependence (real vdW films are incommensurate: all registries average).
#  2. Ge(001)-H 2x1 slab (relaxed): with Si(001)-H (queue 72), the Ge-Si offset from (001) slabs vs (111) slabs checks that
#     the natural offset does not depend on the surface used.
#  3. Explicit Sb2Te3 | Si(111)-H interface at fixed gap (moved here from queue 71; 170 atoms).
# 2026-12-14 (user: only Si(100) from now on): stages 1 and 3 (Si(111)-H interfaces) removed; only the Ge(001)-H slab runs.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue73.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue71.log 2>/dev/null | grep -q "queue 71 finished"; do sleep 120; done
cd research/interfaces/dft
IP=$DMT_WORK/interfaces/ip
if [ ! -f $IP/Ge_001/ip.json ]; then
  log "Ge(001)-H 2x1 slab (relax)"
  nice -n 5 python qe_slab_ip.py --mat Ge --surface 001 --work $IP --np 4 >> $DMT_WORK/queue73_Ge_001.log 2>&1 \
    && log "Ge_001 done: Ev_vac $(python -c "import json;a=json.load(open('$IP/Ge_001/ip.json'));b=json.load(open('$IP/Si_001/ip.json'));c=json.load(open('$IP/Ge/ip.json'));d=json.load(open('$IP/Si/ip.json'));print('%.3f; Ge-Si (001) %.3f vs (111) %.3f'%(a['Ev_vac'],a['Ev_vac']-b['Ev_vac'],c['Ev_vac']-d['Ev_vac']))")" \
    || log "Ge_001 FAILED"
fi
log "queue 73 finished"
