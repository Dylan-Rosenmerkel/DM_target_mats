#!/bin/bash
# Queue 74 (2026-12-12): SrSn2As2(0001) slab, rerun. Queue 67's attempt was OOM-killed (signal 9) in the first SCF: 30 atoms,
# 13 k-points, 70 Ry, pw.x estimate 9.9 GB at -nk 2 while queue 70's HSE run shared the 15 GB box. Now -nk 1 (estimate 7.0 GB)
# and --mem-gb 9 (waits for free RAM before launching). One SCF on the ideal geometry (--no-relax): one SCF takes ~5 h here,
# a relaxation ~50 h, and with Eg ~0.04 eV SrSn2As2 fails the reverse-bias screen whatever its alignment, so the unrelaxed
# value (relaxation error ~0.1 eV) is enough. Runs after queue 75 (Si|InAs superlattice, which follows 72), before 68.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue74.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue75.log 2>/dev/null | grep -q "queue 75 finished"; do sleep 120; done
W=$DMT_WORK/interfaces/ip; m=SrSn2As2
if [ ! -f $W/$m/ip.json ]; then
  log "$m: slab SCF (ideal geometry, -nk 1, waits for 9 GB RAM)"
  nice -n 5 python research/interfaces/dft/qe_slab_ip.py --mat $m --work $W --np 4 --no-relax --nk 1 --mem-gb 9 >> $DMT_WORK/queue74_$m.log 2>&1 \
    && log "$m done: $(python -c "import json;r=json.load(open('$W/$m/ip.json'));print('Ev_vac %.3f dSOC %.3f gapPBE SR/SOC %.3f/%.3f'%(r['Ev_vac'],r['dSOC_VBM'],r['bulk_sr_gap_PBE'],r['bulk_fr_gap_PBE']))")" \
    || log "$m FAILED (see queue74_$m.log)"
fi
log "queue 74 finished"
