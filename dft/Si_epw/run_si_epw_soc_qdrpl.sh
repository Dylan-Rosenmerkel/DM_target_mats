#!/bin/bash
# EPW SOC setup WITH dynamical quadrupoles (2026-12-06). Why: Si has no Born charges but nonzero dynamical quadrupoles, whose long-range
# (1/q) electron-phonon term is not captured by the short-range Wannier interpolation; without it the interpolated couplings depend on
# the coarse grid (here: 12^3/6^3 gives hole rates 17 % below 8^3/4^3). EPW subtracts the quadrupole term before the Bloch -> Wannier
# transform and adds it back analytically on the fine grids whenever quadrupole.fmt is present (qrpl; Brunin et al., PRL 125,
# 136601 (2020); Ponce et al., PRB 2021). Everything else is reused from the PBE SOC setup BASE (phonons, dvscf, nscf, symlinked).
#   QFILE=$DMT_WORK/abinit_si_qdrpl/quadrupole.fmt BASE=Si_soc OUT=Si_soc_qp [QSIGN=-1] bash dft/Si_epw/run_si_epw_soc_qdrpl.sh [NP]
# QSIGN=-1 flips the sign of every Q (control run: the right sign makes the coarse grids agree).
# Then: mkdir -p $DMT_WORK/epw/$OUT/run_conv_<TAG> && ln -sf ../quadrupole.fmt there, and run_si_epw_soc_conv.sh with SOC_DIR=$OUT
# (EPW needs quadrupole.fmt in the working directory of every interpolation run too).
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NP=${1:-16}; QFILE=${QFILE:?}; BASE=${BASE:-Si_soc}; OUT=${OUT:?}; QSIGN=${QSIGN:-1}
S=$DMT_WORK/epw/$BASE; W=$DMT_WORK/epw/$OUT; mkdir -p $W; cd $W
log(){ echo "[$(date -u +%F' '%T)] $*"; }
[ -f epw1.done ] && { log "$W epw1 done"; exit 0; }
[ -f $S/epw1.done ] || { echo "no PBE SOC setup in $S"; exit 1; }
for f in si.save save kpts.txt si.eig si_gw_eig.json; do [ -e $S/$f ] && ln -sfn $S/$f .; done   # si.eig, si_gw_eig.json: GW bases (eig_read)
ls $S/si.dyn* >/dev/null 2>&1 && for f in $S/si.dyn*; do ln -sf $f .; done
cp $S/nscf.in $S/nscf.out $S/scf.out $S/epw1.in .
ln -sfn $DMT_WORK/epw/Si_soc/run_epw_hlw_gamma run_epw_hlw_gamma   # PBE production rates (MC rate tables above the converged range)
python3 - "$QFILE" "$QSIGN" > quadrupole.fmt <<'PYEOF'
import sys
lines = open(sys.argv[1]).read().split('\n'); s = float(sys.argv[2])
print(lines[0])
for l in lines[1:]:
    if l.split():
        p = l.split(); print(f'{int(p[0]):5d} {int(p[1]):5d}  ' + ' '.join(f'{s * float(x):11.6f}' for x in p[2:8]))
PYEOF
cat quadrupole.fmt
log "epw1 (wannierize with quadrupoles, BASE $BASE, sign $QSIGN)"
$DMT_MPIRUN -x OMP_NUM_THREADS -x OPENBLAS_NUM_THREADS -x MKL_NUM_THREADS -n $NP $QE_BIN/epw.x -nk $NP -in epw1.in > epw1.out
grep -q "Error in routine" epw1.out && { echo "EPW error, see $W/epw1.out"; exit 1; }
grep -q "Quadrupole tensor is correctly read" epw1.out || { echo "quadrupoles not read"; exit 1; }
grep -iE "spread|Final State" epw1.out | tail -3 || true
touch epw1.done
