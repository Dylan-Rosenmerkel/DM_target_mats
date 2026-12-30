#!/bin/bash
# run_si_epw_soc_mob.sh (2026-12-10): EPW's own phonon-limited hole drift mobility (SERTA + iterative BTE) at 135 and 185 K,
# on an existing Wannierized SOC setup (default Si_soc_qp: 8^3 k / 4^3 q coarse, with quadrupoles).
# Why: the full-band MC with state-to-state EPW collisions gives mu ~3185 cm2/Vs at 135 K against 2700 measured, and the mobility
# rose with the coarse grid. This is the independent check on the same couplings: if EPW's BTE gives the same mu, the excess is in
# the DFT couplings/bands, not in the MC; if EPW's BTE gives a lower mu, the MC kinematics (k discretisation, wedge lookup) are at fault.
#   SOC_DIR=Si_soc_qp NKF=100 DEG=0.0025 FST=0.18 TAG=k100_d0.0025 bash dft/Si_epw/run_si_epw_soc_mob.sh 16
# Memory: etf_mem=1 (g interpolated per q from disk-backed epmatwp), mp_mesh_k (irreducible k). restart=.true.: a rerun resumes.
# Output: $DMT_WORK/epw/$SOC_DIR/run_mob_$TAG/epw.out ("Drift mobility" blocks, SERTA then IBTE) and mob.json (parsed).
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1   # MPI ranks only (see epw-mpi-core-binding)
NP=${1:-16}; NKF=${NKF:-100}; DEG=${DEG:-0.0025}; FST=${FST:-0.18}; ITER=${ITER:-20}
W=$DMT_WORK/epw/${SOC_DIR:-Si_soc_qp}; cd $W
[ -f epw1.done ] || { echo "no Wannierized setup in $W"; exit 1; }
TAG=${TAG:-k${NKF}_d${DEG}}; R=run_mob_$TAG
[ -f $R/done ] && { echo "$R done"; exit 0; }
read VBM CBM < <(grep "highest occupied, lowest unoccupied" nscf.out | tail -1 | awk '{print $(NF-1), $NF}')
NK=$(grep -o "nk1=[0-9]*" epw1.in | head -1 | cut -d= -f2); NQ=$(grep -o "nq1=[0-9]*" epw1.in | head -1 | cut -d= -f2)
mkdir -p $R; cd $R
for f in ../crystal.fmt ../ksdata.fmt ../epwdata.fmt ../vmedata.fmt ../dmedata.fmt ../wigner.fmt ../si.epmatwp ../si.ukk ../si.save ../save ../quadrupole.fmt; do [ -e "$f" ] && ln -sf "$f" .; done
cat > epw.in <<EOI
&inputepw prefix='si', amass(1)=28.0855, outdir='./', dvscf_dir='./save', nbndsub=16, use_ws=.true., asr_typ='crystal',
  nk1=$NK, nk2=$NK, nk3=$NK, nq1=$NQ, nq2=$NQ, nq3=$NQ,
  elph=.true., epwwrite=.false., epwread=.true., wannierize=.false., etf_mem=1, lifc=.false.,
  scattering=.true., scattering_serta=.true., iterative_bte=.true., mob_maxiter=$ITER, broyden_beta=1.0,
  int_mob=.false., carrier=.true., ncarrier=-1.0E13, mp_mesh_k=.true., epmatkqread=.false.,
  restart=.true., restart_step=200, selecqread=.false.,
  efermi_read=.true., fermi_energy=$VBM, fsthick=$FST, nstemp=2, temps=135, 185, degaussw=$DEG,
  nkf1=$NKF, nkf2=$NKF, nkf3=$NKF, nqf1=$NKF, nqf2=$NKF, nqf3=$NKF /
EOI
echo "[$(date -u +%F' '%T)] EPW BTE mobility $TAG in $W (coarse ${NK}^3 k / ${NQ}^3 q, fine ${NKF}^3, fsthick $FST, deg $DEG)"
$DMT_MPIRUN -x OMP_NUM_THREADS -x OPENBLAS_NUM_THREADS -x MKL_NUM_THREADS -n $NP $QE_BIN/epw.x -nk $NP -in epw.in > epw.out
grep -q "Error in routine" epw.out && { echo "EPW error, see $W/$R/epw.out"; exit 1; }
python3 - <<'PYEOF'
# Keep the mobility section lines (the tensor layout differs between EPW versions; read them, do not regex the numbers blindly).
import json, re
sec = [l for l in open('epw.out').read().splitlines() if re.search(r'[Mm]obility|Iteration number|^\s+1[38]5\.0000', l)]
json.dump({'lines': sec}, open('mob.json', 'w'), indent=1)
print('\n'.join(sec[-30:]))
PYEOF
touch done
