#!/bin/bash
# Dec 18 (gap closing, user OK): settle the phonon-assisted Auger coefficient at the HIGH densities of the collection layer, 135 K.
# Why: in the C(T, n) map (k = 6000, eta >= 1.25 meV, seeds 101/202/303) the two eta-extrapolation forms (a/eta + b vs
# a/eta + b + c eta) differ by up to x1.5 at 1e20-2e20 and the seed-to-seed scatter of b exceeds its bootstrap error.
# Here: 3x the samples (k = 18000), eta down to 0.625 meV, a new seed (404), at 1e19 / 3e19 / 1e20 / 2e20 (gaps as ctn_points.txt).
# Usage: run_auger_hd.sh N_INDEX NPROC   (N_INDEX 0..3 selects the density; one queue job per density)
# Then impurity-assisted Auger at 1e20 and 3e19 with 4x the samples (MODE=imp, N_INDEX 4..5).
set -e
I=$1; NP=${2:-8}
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0
source ../../../scripts/env.sh >/dev/null 2>&1
R=../results
read MODE T N EG K ETAS SEED TAG <<<"$(sed -n "$((I + 1))p" <<'EOL'
pa 135 1e+19 1.0987 18000 0.000625,0.00125,0.0025,0.005,0.01,0.02,0.04 404 pa_hd_135_1e+19_s404
pa 135 3e+19 1.0753 18000 0.000625,0.00125,0.0025,0.005,0.01,0.02,0.04 404 pa_hd_135_3e+19_s404
pa 135 1e+20 1.0424 18000 0.000625,0.00125,0.0025,0.005,0.01,0.02,0.04 404 pa_hd_135_1e+20_s404
pa 135 2e+20 1.0162 18000 0.000625,0.00125,0.0025,0.005,0.01,0.02,0.04 404 pa_hd_135_2e+20_s404
imp 135 1e+20 1.0424 6000 0.0025,0.005,0.01,0.02,0.04 404 imp_hd_135_1e+20_s404
imp 135 3e+19 1.0753 6000 0.0025,0.005,0.01,0.02,0.04 404 imp_hd_135_3e+19_s404
EOL
)"
OUT=$R/auger_${TAG}${SFX}.json     # opt-in (Dec 18 night): WDIR=<18-function model> SFX=_hot18
[ -f $OUT ] && { echo "exists: $OUT"; exit 0; }
echo "== $(date +%H:%M) $MODE T=$T n=$N eg=$EG k=$K etas=$ETAS seed=$SEED"
python -u phonon_auger.py --mode $MODE ${WDIR:+--wdir $WDIR} --T $T --n $N --eg $EG --m 100000 --k $K --etas $ETAS --seed $SEED --nproc $NP --out $OUT 2>&1 \
  | grep -v "read k" | tail -n 4
echo "== $(date +%H:%M) done $OUT"
