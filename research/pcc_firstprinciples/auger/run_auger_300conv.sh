#!/bin/bash
# Settle the 300 K phonon-assisted Auger value (scatter 2.9-4.3e-32 between runs): smaller eta (down to 1.25 meV), 1.5x the
# samples of the conv runs, two new seeds at 1e19. Waits for tmux session fppcc_aug2 (seed-2 runs) to finish first.
set -e
cd "$(dirname "$0")"; source ../../../scripts/env.sh >/dev/null 2>&1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
while tmux has-session -t fppcc_aug2 2>/dev/null; do sleep 120; done
SEED=$1; OUT=../results/auger_pa_w12_300_1e19_eta1p25_s${SEED}.json
[ -f $OUT ] && exit 0
python -u phonon_auger.py --mode pa --T 300 --n 1e19 --eg 1.050 --m 100000 --k 9000 \
  --etas 0.00125,0.0025,0.005,0.01,0.02,0.04 --seed $SEED --nproc 8 --out $OUT 2>&1 | grep -v "read k"
