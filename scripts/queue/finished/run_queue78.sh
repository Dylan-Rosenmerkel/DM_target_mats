#!/bin/bash
# Queue 78 (2026-12-14, user: "queue the Sn2As2-terminated slab"; only Si(100) from now on). Queue 74's half-Sr-terminated
# SrSn2As2(0001) slab gave Ev_vac -2.31 eV (work function 2.48 eV, near Sr metal): the outer Sr half-layer's surface dipole sets the
# vacuum level. This runs the other limit: both face Sr layers removed, so each face ends on the As plane of a Sn2As2 block
# (qe_slab_ip.py --term As; As12Sn12Sr4, hole-doped). One SCF, ideal geometry, -nk 1. The two terminations bracket how far the
# vacuum route can move with the surface; neither is the interface. Reuses queue 74's bulk runs. Replaces paused queue 68 in lane A.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue78.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
W=$DMT_WORK/interfaces/ip; m=SrSn2As2; k=${m}_Asterm
mkdir -p $W/$k
for f in $W/$m/bulk_* $W/$m/pp_bulk_* $W/$m/tmp_bulk_*; do [ -e $W/$k/$(basename $f) ] || cp -r $f $W/$k/; done
if [ ! -f $W/$k/ip.json ]; then
  log "$k: slab SCF (Sr-free As-terminated faces, ideal geometry, -nk 1, waits for 9 GB RAM)"
  nice -n 5 python research/interfaces/dft/qe_slab_ip.py --mat $m --term As --label Asterm --work $W --np 4 --no-relax --nk 1 --mem-gb 9 >> $DMT_WORK/queue78_$k.log 2>&1 \
    && log "$k done: Ev_vac $(python -c "import json;r=json.load(open('$W/$k/ip.json'));h=json.load(open('$W/$m/ip.json'));print('%.3f (half-Sr faces: %.3f)'%(r['Ev_vac'],h['Ev_vac']))")" \
    || log "$k FAILED (see queue78_$k.log)"
fi
log "queue 78 finished"
