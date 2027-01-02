#!/bin/bash
# Direct and phonon-assisted eeh Auger on the 12^3 EPW model at the temperatures/densities of the PCC layer (and 300 K).
# Gaps as in the earlier direct runs (BGN-narrowed for the degenerate cases). Usage: bash auger/run_auger_scan.sh NPROC [K]
set -e
NP=${1:-8}; K=${2:-2000}
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
R=../results
while read T N EG TAG; do
  for MODE in direct pa; do
    OUT=$R/auger_${MODE}_w12_${TAG}.json
    [ -f $OUT ] && continue
    python -u phonon_auger.py --mode $MODE --T $T --n $N --eg $EG --m 100000 --k $K --etas 0.005,0.01,0.02,0.04 \
      --nproc $NP --out $OUT 2>&1 | grep -v "read k"
  done
done <<'EOL'
135 1e19 1.09 135_1e19
135 1e20 1.032 135_1e20
135 3e19 1.068 135_3e19
135 1e18 1.159 135_1e18
300 1e18 1.1245 300_1e18
EOL
