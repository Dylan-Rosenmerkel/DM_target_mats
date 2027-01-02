#!/bin/bash
# Queue 72 (2026-12-12, user: "Also work in other geometries"). Runs after queue 75 (since 2026-12-13) and queue 76 (a no-op since
# 2026-12-14), before 74 and 68. While queue 77 (one core) is still running it uses 3 cores (pw.x -nk 1: QE needs np divisible by
# the pool count), else 4.
#  1. Si(001)-H 2x1 monohydride slab (relaxed): CCD wafers are (001), so the thinned backside is Si(001), while every Si
#     reference so far is the (111)-H slab. The difference Ev_vac(Si_001) - Ev_vac(Si) is the surface-orientation
#     uncertainty of the ionization-potential route, and the CCD-relevant reference.
#  2. Ideal (unrelaxed) InAs(110) slab, one SCF: the accepted partial relaxation vs none bounds the relaxation error.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue72.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue76.log 2>/dev/null | grep -q "queue 76 finished"; do sleep 120; done
W=$DMT_WORK/interfaces/ip
np_now(){ { tail -n1 $DMT_WORK/queue77.log 2>/dev/null | grep -q "queue 77 finished" || grep -q "^77 " $DMT_REPO/scripts/queue/paused.txt; } && echo "--np 4" || echo "--np 3 --nk 1"; }   # 4 cores once queue 77 is finished or paused
ev(){ python -c "import json;r=json.load(open('$W/$1/ip.json'));print('Ev_vac %.3f (macro flatness %.3f, vac hi-lo %.3f)'%(r['Ev_vac'],r['macro_flatness_eV'],r['V_vac_hi']-r['V_vac_lo']))"; }
if [ ! -f $W/Si_001/ip.json ]; then
  log "Si(001)-H 2x1 slab (relax)"
  nice -n 5 python research/interfaces/dft/qe_slab_ip.py --mat Si --surface 001 --work $W $(np_now) >> $DMT_WORK/queue72_Si_001.log 2>&1 \
    && log "Si_001 done: $(ev Si_001); Si(111)-H: $(ev Si)" || log "Si_001 FAILED"
fi
if [ ! -f $W/InAs_ideal/ip.json ]; then
  log "InAs(110) ideal (unrelaxed) slab"
  nice -n 5 python research/interfaces/dft/qe_slab_ip.py --mat InAs --label ideal --no-relax --work $W $(np_now) >> $DMT_WORK/queue72_InAs_ideal.log 2>&1 \
    && log "InAs_ideal done: $(ev InAs_ideal); accepted geometry: $(ev InAs)" || log "InAs_ideal FAILED"
fi
log "queue 72 finished"
