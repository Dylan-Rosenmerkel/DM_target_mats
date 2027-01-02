#!/bin/bash
# Queue 84 (2026-12-19). DFT band alignment of the wide-screen shortlist that had only electronegativity (Butler-Ginley,
# +-0.58 eV) edges: beta-FeSi2 (Eg 0.85 eV, epitaxial on Si(100), CMOS-compatible), Mg2Si (0.77), CrSi2 (0.35), FeS2 pyrite
# (0.95) and 2H-MoTe2 (vdW, ~0.9). Rule: Si's valence-band top must lie inside the absorber gap (README, wide screen).
# Stage 1: branch-point alignment (bpe_align.py, bulk PBE, COD structures in research/interfaces/data/cod).
# Stage 2: HSE06 edge shifts, scalar-relativistic set, same reference as Si in results/dft_hse_edges_sr.json (k6/q3).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue84.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
log "stage 1: BPE alignment (Si Mg2Si CrSi2 FeS2 MoTe2 FeSi2)"
nice -n 5 python research/interfaces/dft/bpe_align.py --np 4 --mats Si Mg2Si CrSi2 FeS2 MoTe2 FeSi2 >> $DMT_WORK/queue84_bpe.log 2>&1 \
  && log "BPE done" || log "BPE FAILED (see queue84_bpe.log)"
R=research/interfaces/results/dft_hse_edges_sr.json
for spec in "Mg2Si 6 3" "MoTe2 4 2" "CrSi2 4 2" "FeS2 4 2" "FeSi2 2 2"; do
  set -- $spec
  if python3 -c "import json,sys; d=json.load(open('$R')); sys.exit(0 if '$1' in d else 1)"; then log "HSE $1 already in $R, skip"; continue; fi
  log "HSE $1 (k$2 q$3)"
  nice -n 5 python research/interfaces/dft/hybrid_edge_shift.py --mat $1 --k $2 --nq $3 --np 4 --sr --results $R \
    >> $DMT_WORK/queue84_hse_$1.log 2>&1 && log "HSE $1 done" || log "HSE $1 FAILED (see queue84_hse_$1.log)"
done
log "queue 84 finished"
