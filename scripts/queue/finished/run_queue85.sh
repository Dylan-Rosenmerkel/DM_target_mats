#!/bin/bash
# Queue 85 (2026-12-20). Follows queue 84 (no compute downtime, user 2026-12-19).
# Stage 1: 2H-MoTe2(0001) 4-layer slab, valence-band top vs vacuum (SR set, D3, COD cell). MoTe2 on Si(001)-H is a van der Waals
#          junction: no bonds across it, so the vacuum (Anderson) rule applies, not the branch-point rule of queue 84 (which put
#          MoTe2 0.26-0.50 eV below Si). Compared with Si(001)-H (dft_ip.json Si_001, Ev_vac_SR); HSE shift from queue 84.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue85.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue84.log 2>/dev/null | grep -q "queue 84 finished"; do sleep 120; done
D=research/interfaces/dft; R=research/interfaces/results
if ! python -c "import json,sys;sys.exit(0 if 'MoTe2' in json.load(open('$R/dft_ip.json')) else 1)" 2>/dev/null; then
  log "stage 1: MoTe2(0001) 4-layer slab, Ev vs vacuum (SR, D3)"
  nice -n 5 python $D/qe_slab_ip.py --mat MoTe2 --sr --vdw --nql 4 --np 4 >> $DMT_WORK/queue85_MoTe2.log 2>&1 \
    && log "stage 1 done: $(python -c "
import json;r=json.load(open('$R/dft_ip.json'));h=json.load(open('$R/dft_hse_edges_sr.json'))
m=r['MoTe2'];s=r['Si_001'];d=m['Ev_vac_SR']-s['Ev_vac_SR'];c=h['MoTe2']['dEv']-h['Si']['dEv']
print('MoTe2 Ev_vac %.3f, Si(001)-H %.3f (SR): Ev-Ev(Si) PBE %+.3f, +HSE %+.3f'%(m['Ev_vac_SR'],s['Ev_vac_SR'],d,d+c))")" \
    || log "stage 1 FAILED (see queue85_MoTe2.log)"
fi
log "queue 85 finished"
