#!/bin/bash
# EPW setup with G0W0-corrected bands (2026-12-04): same SOC calculation as $DMT_WORK/epw/Si_soc (run_si_epw_soc.sh: PBE phonons,
# dvscf, nscf wave functions all reused), but the Wannierization reads the coarse-grid eigenvalues from si.eig (EPW eig_read):
# PBE+SOC energies + scalar G0W0 corrections (si_gw_yambo.py -> si_gw_eig.py). The Wannier Hamiltonian (si_hr.dat, used by the
# hole MC for the bands) and EPW's interpolated energies then carry the GW band shapes; the electron-phonon matrix elements stay PBE.
# Afterwards: run_si_epw_soc_conv.sh with SOC_DIR=Si_soc_gw EIG_READ=1 for the low-energy linewidths, and hole_field_mc_fullband.py
# on $DMT_WORK/epw/Si_soc_gw (its run_epw_hlw_gamma -> the PBE production rates, used above the converged-rate energy range).
#   QP_JSON=$DMT_WORK/yambo_si/k8/qp.json bash dft/Si_epw/run_si_epw_soc_gw.sh [NP]
# 2026-12-07: OUT (default Si_soc_gw) and GW_SMOOTH=1 (smooth Delta(E) instead of per-k corrections, see si_gw_eig.py), e.g.
#   GW_SMOOTH=1 OUT=Si_soc_gws bash dft/Si_epw/run_si_epw_soc_gw.sh 16
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
NP=${1:-16}; QP_JSON=${QP_JSON:-$DMT_WORK/yambo_si/k8/qp.json}
S=$DMT_WORK/epw/Si_soc; W=$DMT_WORK/epw/${OUT:-Si_soc_gw}; export GW_SMOOTH=${GW_SMOOTH:-0}; mkdir -p $W; cd $W
log(){ echo "[$(date -u +%F' '%T)] $*"; }
[ -f epw1.done ] && { log "$W epw1 done"; exit 0; }
[ -f $S/epw1.done ] || { echo "no PBE SOC setup in $S"; exit 1; }
for f in si.save save si.dyn0 kpts.txt; do [ -e $S/$f ] && ln -sfn $S/$f .; done
ls $S/si.dyn* >/dev/null 2>&1 && for f in $S/si.dyn*; do ln -sf $f .; done
cp $S/nscf.in $S/nscf.out $S/scf.out .
ln -sfn $S/run_epw_hlw_gamma run_epw_hlw_gamma                 # PBE production rates (high-energy part of the MC rate tables)
log "si.eig from $QP_JSON (GW_SMOOTH=$GW_SMOOTH)"
python3 $DMT_REPO/dft/Si_epw/si_gw_eig.py $QP_JSON $W
sed -e "s/wannierize=.true.,/wannierize=.true., eig_read=.true.,/" $S/epw1.in > epw1.in
grep -q "eig_read=.true." epw1.in || { echo "could not set eig_read"; exit 1; }
log "epw1 (wannierize with G0W0 eigenvalues, 16 spinor WFs)"
$DMT_MPIRUN -x OMP_NUM_THREADS -x OPENBLAS_NUM_THREADS -x MKL_NUM_THREADS -n $NP $QE_BIN/epw.x -nk $NP -in epw1.in > epw1.out
grep -q "Error in routine" epw1.out && { echo "EPW error, see $W/epw1.out"; exit 1; }
grep -q "Reading external electronic eigenvalues" epw1.out || { echo "eig_read not applied"; exit 1; }
grep -iE "spread|Final State" epw1.out | tail -3 || true
touch epw1.done
