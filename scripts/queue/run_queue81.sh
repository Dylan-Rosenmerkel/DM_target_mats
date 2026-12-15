#!/bin/bash
# Queue 81 (2026-12-15): HSE06 bulk edge shifts for the wide-screen bridge legs (GaAs, CdTe, ZnTe, HgTe), so the (110)
# superlattice offsets of queue 79 get the same hybrid correction as Si|InAs (scripts/si_inas_offset.py). The FR PseudoDojo
# set has no Ga/Zn/Cd/Hg here (pseudo-dojo.org refused the download), so these use the scalar-relativistic set of qe_offset.py
# (--sr); Si and InAs are rerun with it so every correction is a same-set difference (and InAs checks the FR value -0.476).
# HgTe is a PBE semimetal: run smeared, treat its dEv as indicative only. After queue 79, before queue 80.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue81.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue79.log 2>/dev/null | grep -q "queue 79 finished"; do sleep 120; done
H=$DMT_WORK/interfaces/hse_sr; R=research/interfaces/results/dft_hse_edges_sr.json
for m in Si GaAs InAs CdTe ZnTe HgTe; do
  [ -f $H/$m/k6_q6/hse_edges.json ] && continue
  sm=""; [ $m = HgTe ] && sm="--smear"
  log "$m: HSE06 edge shift (SR pseudos, 80 Ry)"
  nice -n 5 python research/interfaces/dft/hybrid_edge_shift.py --sr $sm --mat $m --k 6 --nq 6 --ecut 80 --np 4 --work $H --results $R \
    >> $DMT_WORK/queue81_hse.log 2>&1 \
    && log "$m HSE done: $(python -c "import json;r=json.load(open('$H/$m/k6_q6/hse_edges.json'));print('dEv %+.3f dEc %+.3f gap PBE/HSE %.3f/%.3f'%(r['dEv'],r['dEc'],r['pbe_gap'],r['hse_gap']))")" \
    || log "$m HSE FAILED"
done
log "queue 81 finished"
