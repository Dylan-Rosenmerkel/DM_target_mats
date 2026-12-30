#!/bin/bash
# 8 sp3 Wannier functions of Si (PBE, scalar relativistic, ONCV 40 Ry) on a 16^3 grid, frozen window to VBM + 2.3 eV:
# the band model ('wan16sp3') that auger/validate_bands.py passed off-grid (holes 0.23 meV rms, electrons 2.2 meV rms).
# Rebuilt on Saturn because the original lived in the cloud container's $DMT_WORK. Used by calc/band_params.py for the
# conduction valleys (Nc, m_l, m_t), which the 8^3 SOC models of the diffusion work do not interpolate (m_l 0.34).
# Usage: bash calc/build_wan16sp3.sh [NP]   -> $DMT_WORK/pcc_fp/wan16sp3/{si_hr.dat,si_wsvec.dat}
set -euo pipefail
NP=${1:-8}
: "${DMT_WORK:?source scripts/env.sh first}"
HERE=$(cd "$(dirname "$0")" && pwd)
PSEUDO=${PSEUDO_DIR:-$HOME/software/DM_target_mats/dft/Si_epw/pseudo}
W=$DMT_WORK/pcc_fp/wan16sp3; mkdir -p $W; cd $W
export OMP_NUM_THREADS=1
MPI="${DMT_MPIRUN:-mpirun} -np $NP"
[ -f si_hr.dat ] && grep -q DONE run.log 2>/dev/null && { echo "already built: $W"; exit 0; }
rm -f run.log
cat > scf.in <<EOF
&control calculation='scf', prefix='si', pseudo_dir='$PSEUDO', outdir='./' /
&system ibrav=2, celldm(1)=10.2631, nat=2, ntyp=1, ecutwfc=40 /
&electrons conv_thr=1d-12 /
ATOMIC_SPECIES
  Si 28.0855 Si_ONCV_PBE-1.0.upf
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25
K_POINTS automatic
12 12 12 0 0 0
EOF
$MPI $QE_BIN/pw.x -nk $NP -in scf.in > scf.out
grep -q 'convergence has been achieved' scf.out || { echo "scf not converged"; exit 1; }
VBM=$(grep 'highest occupied' scf.out | awk '{print $5}')
FROZ=$(python3 -c "print(f'{$VBM + 2.3:.4f}')")
python3 - <<'EOF' > kpts_crys.txt
n = 16
pts = [(i / n, j / n, k / n) for i in range(n) for j in range(n) for k in range(n)]
print('K_POINTS crystal'); print(len(pts))
for p in pts: print(f'{p[0]:.8f} {p[1]:.8f} {p[2]:.8f} {1 / len(pts):.6e}')
EOF
sed -e "s/calculation='scf'/calculation='nscf'/" -e "s/ecutwfc=40 \//ecutwfc=40, nbnd=16, nosym=.true., noinv=.true. \//" \
    -e '/K_POINTS automatic/,$d' scf.in > nscf.in
cat kpts_crys.txt >> nscf.in
$MPI $QE_BIN/pw.x -nk $NP -in nscf.in > nscf.out
cat > si.win <<EOF
num_wann = 8
num_bands = 16
dis_win_max = 22.0
dis_froz_max = $FROZ
dis_num_iter = 4000
num_iter = 2000
use_ws_distance = .true.
write_hr = .true.
begin unit_cell_cart
bohr
-5.13155 0.0 5.13155
0.0 5.13155 5.13155
-5.13155 5.13155 0.0
end unit_cell_cart
begin atoms_cart
bohr
Si 0.0 0.0 0.0
Si 2.565775 2.565775 2.565775
end atoms_cart
begin projections
Si:sp3
end projections
mp_grid = 16 16 16
begin kpoints
EOF
tail -n +3 kpts_crys.txt | awk '{print $1, $2, $3}' >> si.win
echo "end kpoints" >> si.win
WAN=${WANNIER90_X:-wannier90.x}
$WAN -pp si
cat > pw2wan.in <<EOF
&inputpp outdir='./', prefix='si', seedname='si', write_mmn=.true., write_amn=.true., write_unk=.false. /
EOF
$MPI $QE_BIN/pw2wannier90.x -in pw2wan.in > pw2wan.out
$WAN si
grep -q 'All done' si.wout || { echo "wannier90 failed"; exit 1; }
OM=$(grep 'Omega Total' si.wout | tail -1 | awk '{print $(NF)}')
python3 -c "import sys; sys.exit(0 if $OM < 30 else 1)" || { echo "spread $OM A^2 too large: bad projections"; exit 1; }
rm -rf si.save/wfc*.dat si.mmn si.amn                    # disk: keep the Hamiltonian and the logs
echo "VBM $VBM froz $FROZ" >> run.log
grep 'Omega Total' si.wout | tail -1 >> run.log
echo DONE >> run.log
