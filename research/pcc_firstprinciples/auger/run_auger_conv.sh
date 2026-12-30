#!/bin/bash
# Follow-up to run_auger_scan.sh: (1) 300 K at the degenerate densities, so C(135 K)/C(300 K) can be taken at fixed density
# (Dziewior & Schmid measured degenerate n-type Si); gaps narrowed by the same amount as at 135 K. (2) Convergence of the
# eta -> 0 extrapolation at 135 K / 1e19: three times the samples, a smaller eta, a different seed.
set -e
NP=${1:-8}
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
R=../results
while read T N EG TAG K ETAS SEED; do
  for MODE in direct pa; do
    OUT=$R/auger_${MODE}_w12_${TAG}.json
    [ -f $OUT ] && continue
    python -u phonon_auger.py --mode $MODE --T $T --n $N --eg $EG --m 100000 --k $K --etas $ETAS --seed $SEED \
      --nproc $NP --out $OUT 2>&1 | grep -v "read k"
  done
done <<'EOL'
300 1e19 1.050 300_1e19 2000 0.005,0.01,0.02,0.04 11
300 1e20 0.990 300_1e20 2000 0.005,0.01,0.02,0.04 11
135 1e19 1.09 135_1e19_conv 6000 0.0025,0.005,0.01,0.02,0.04 23
300 1e19 1.050 300_1e19_conv 6000 0.0025,0.005,0.01,0.02,0.04 23
EOL
