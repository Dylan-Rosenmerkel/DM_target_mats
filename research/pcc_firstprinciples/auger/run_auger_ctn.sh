#!/bin/bash
# C(T, n) map of eeh Auger (direct + phonon-assisted) on the 12^3 EPW model: T = 100/135/185/250/300 K x n = 1e18..2e20.
# Gaps: Varshni Eg(T) - RPA BGN(n) (results/bgn_rpa.json, linear in T between 135 and 300 K) -> ctn_points.txt.
# Env: WDIR (EPW model folder, default the 12^3 8-function model), SEED (default 101), SFX (output suffix), MODES (default 'direct pa'), POINTS (points file, default ctn_points.txt). Converged settings: k = 6000, eta down to 1.25 meV. Usage: run_auger_ctn.sh CHAIN NCHAINS NPROC (points i % NCHAINS == CHAIN)
set -e
CH=$1; NCH=$2; NP=${3:-8}
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# numpy madvises huge pages for big arrays; on fragmented memory every such fault does a failing direct compaction (memory stall
# ~35 %, blocked the queue on Dec 17 20:16). Off:
export NUMPY_MADVISE_HUGEPAGE=0
# chains 2-3 wait for the tmux 300 K runs (fppcc_aug3, 16 cores outside the queue) so the 65-core cap holds
if [ $CH -ge 2 ] && [ -z "$NOWAIT" ]; then while tmux has-session -t fppcc_aug3 2>/dev/null; do sleep 120; done; fi
R=../results; i=0
while read T N EG; do
  if [ $((i % NCH)) -eq $CH ]; then
    for MODE in ${MODES:-direct pa}; do
      OUT=$R/auger_${MODE}_ctn_${T}_${N}${SFX}.json
      [ -f $OUT ] && continue
      echo "== $(date +%H:%M) $MODE T=$T n=$N eg=$EG"
      python -u phonon_auger.py --mode $MODE ${WDIR:+--wdir $WDIR} --T $T --n $N --eg $EG --m 100000 --k 6000 \
        --etas 0.00125,0.0025,0.005,0.01,0.02,0.04 --seed ${SEED:-101} --nproc $NP --out $OUT 2>&1 | grep -v "read k" | tail -n 2
    done
  fi
  i=$((i + 1))
done < <(awk '{print ($1==135||$1==185)?0:1, $0}' ${POINTS:-ctn_points.txt} | sort -s -k1,1n | cut -d' ' -f2-)
