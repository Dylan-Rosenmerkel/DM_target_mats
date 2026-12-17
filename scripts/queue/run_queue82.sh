#!/bin/bash
# Queue 82 (2026-12-17). SrCd2Sb2 (user 2026-12-16: "look at this SrCd2Sb") and the fewer-links routes (README 3g).
# Stage 1: branch-point (charge-neutrality) alignment, bulk only (dft/bpe_align.py): Si, Ge, AlAs, GaAs, InAs, ZnTe, CdTe, HgTe,
#          SrCd2Sb2; validated against every explicit superlattice offset we have. Vacuum slabs are skipped for SrCd2Sb2: the
#          Zintl half-Sr vs anion faces of SrSn2As2 differed by 2.7 eV (README 3f), so they would not constrain a bonded junction.
# Stage 2: HSE06 edge shifts, same scalar-relativistic pseudopotentials, Si and SrCd2Sb2 (results/dft_hse_edges_sr.json).
# Runs after queue 81 (cancelled stub that follows queue 79); queue 80 follows it.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue82.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue81.log 2>/dev/null | grep -q "queue 81 finished"; do sleep 120; done
D=research/interfaces/dft; R=research/interfaces/results
if [ ! -f $DMT_WORK/interfaces/bpe/stage1.done ]; then
  log "stage 1: branch-point alignment (bulk PBE, 9 materials)"
  nice -n 5 python $D/bpe_align.py --np 4 >> $DMT_WORK/queue82_bpe.log 2>&1 \
    && touch $DMT_WORK/interfaces/bpe/stage1.done \
    && log "stage 1 done: $(python -c "import json;r=json.load(open('$R/bpe_align.json'));print('rms %.3f eV over %d pairs; SrCd2Sb2 Ev-Ev(Si) PBE %+.3f'%(r.get('validation_rms',float('nan')),len(r.get('validation',[])),r['Ev_minus_EvSi_PBE']['SrCd2Sb2']))")" \
    || log "stage 1 FAILED (see queue82_bpe.log)"
fi
for spec in "Si 6 3" "SrCd2Sb2 4 2"; do
  set -- $spec
  python -c "import json,sys;sys.exit(0 if '$1' in json.load(open('$R/dft_hse_edges_sr.json')) else 1)" 2>/dev/null && continue
  log "stage 2: HSE06 edge shift $1 (SR set, k$2 q$3)"
  nice -n 5 python $D/hybrid_edge_shift.py --mat $1 --sr --smear --k $2 --nq $3 --np 4 --results $R/dft_hse_edges_sr.json \
      --work $DMT_WORK/interfaces/hse_sr >> $DMT_WORK/queue82_hse_$1.log 2>&1 \
    && log "stage 2 $1 done: $(python -c "import json;r=json.load(open('$R/dft_hse_edges_sr.json'))['$1'];print('dEv %+.3f dEc %+.3f gap PBE/HSE %.2f/%.2f'%(r['dEv'],r['dEc'],r['pbe_gap'],r['hse_gap']))")" \
    || log "stage 2 $1 FAILED (see queue82_hse_$1.log)"
done
log "queue 82 finished"
