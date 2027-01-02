#!/bin/bash
# Is our PA 135/300 ratio (0.78, converged runs, seed 23) robust? Older k=2000 runs gave 0.47 (1e19) and 0.56 (1e18), like BK's 0.54.
# Chain A: 300 K then 135 K at 1e19, new seed. Chain B: 300 K then 135 K at 1e18 (BK's density), converged settings.
set -e
cd "$(dirname "$0")"; source ../../../scripts/env.sh >/dev/null 2>&1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
R=../results
run() { T=$1 N=$2 EG=$3 TAG=$4 SEED=$5; OUT=$R/auger_pa_w12_${TAG}.json; [ -f $OUT ] && return
  python -u phonon_auger.py --mode pa --T $T --n $N --eg $EG --m 100000 --k 6000 --etas 0.0025,0.005,0.01,0.02,0.04 \
    --seed $SEED --nproc 8 --out $OUT 2>&1 | grep -v "read k"; }
if [ "$1" = A ]; then run 300 1e19 1.050 300_1e19_conv_s31 31; run 135 1e19 1.09 135_1e19_conv_s31 31; fi
if [ "$1" = B ]; then run 300 1e18 1.1245 300_1e18_conv 23; run 135 1e18 1.159 135_1e18_conv 23; fi
