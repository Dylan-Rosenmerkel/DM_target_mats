#!/bin/bash
# Impurity-assisted eeh Auger (phonon_auger.py --mode imp) at the doping of the collection layer, 135 K, and one 300 K point.
set -e
NP=${1:-8}
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
R=../results
while read T N EG TAG; do
  OUT=$R/auger_imp_w12_${TAG}.json
  [ -f $OUT ] && continue
  python -u phonon_auger.py --mode imp --T $T --n $N --eg $EG --m 100000 --k 1500 --etas 0.005,0.01,0.02,0.04 \
    --nproc $NP --out $OUT 2>&1 | grep -v "read k"
done <<'EOL'
135 1e19 1.09 135_1e19
135 1e20 1.032 135_1e20
135 3e19 1.068 135_3e19
300 1e19 1.050 300_1e19
EOL
