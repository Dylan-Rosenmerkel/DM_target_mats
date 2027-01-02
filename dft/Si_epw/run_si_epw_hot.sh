#!/bin/bash
# Hot-carrier electron-phonon scattering rates of Si from first principles (QE + DFPT + EPW), for the charge-yield cascade: step B3 of
# docs/theory/near_gap_plan_2026-12-02.md. Replaces the one fitted deformation potential D of CascadeELF by the DFPT/EPW rates of
# every state up to ~8 eV above the band edges (electrons) and below the VBM (holes).
# Reuses the DFPT phonons and dvscf of dft/Si_epw/run_si_epw.sh ($DMT_WORK/epw/Si); adds an nscf with 40 bands and a Wannierization
# with s, p, d orbitals on each Si (18 functions) so that the conduction bands are interpolated up to ~9 eV above the VBM.
# Output: linewidth.elself.<T>K (mode-resolved Im Sigma per state, iverbosity 3) at T = 1 K (emission only), 100-300 K (CCD operating points; Lewis 2025 163/213/233 K; Canfield 300 K).
#   bash dft/Si_epw/run_si_epw_hot.sh [NP]        work dir: $DMT_WORK/epw/Si_hot     (NKF random k, NQF^3 fine q: env overrides)
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
NP=${1:-2}; NQ=${NQ:-4}; NK=${NK:-8}; NKR=${NKR:-1500}; NQF=${NQF:-16}
SRC=$DMT_WORK/epw/Si; W=$DMT_WORK/epw/Si_hot; mkdir -p $W; cd $W
PS=$DMT_REPO/dft/Si_epw/pseudo
MPI="$DMT_MPIRUN -n $NP"
log(){ echo "[$(date -u +%F' '%T)] $*"; }
until [ -f $SRC/q2r.done ] && [ -d $SRC/save ]; do sleep 60; done          # DFPT of the absorption run
[ -d save ] || cp -r $SRC/save .
[ -d si.save ] || cp -r $SRC/si.save .
for f in $SRC/si.dyn* $SRC/si.fc; do [ -e $(basename $f) ] || cp $f .; done
SYS="  ibrav=2, celldm(1)=10.2631, nat=2, ntyp=1, ecutwfc=40"
ATOMS="ATOMIC_SPECIES
  Si 28.0855 Si_ONCV_PBE-1.0.upf
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25"
VBM=$(grep "highest occupied level" $SRC/scf.out | tail -1 | awk '{print $NF}')

# 1. NSCF with many empty bands on the full coarse grid
if [ ! -f nscf.done ]; then
cp $SRC/kpts.txt .
cat > nscf.in <<EOF
&control calculation='nscf', prefix='si', pseudo_dir='$PS', outdir='./' /
&system $SYS, nbnd=40 /
&electrons conv_thr=1d-12, diago_full_acc=.true. /
$ATOMS
K_POINTS crystal
$(cat kpts.txt)
EOF
log "nscf 40 bands"; $MPI $QE_BIN/pw.x -nk $NP -in nscf.in > nscf.out && touch nscf.done; fi

# 2. Wannierize s, p, d on each Si (18 functions); frozen window to VBM + 9 eV, disentanglement window to VBM + 28 eV
FROZ=$(python3 -c "print(round($VBM + 9.0, 3))"); WIN=$(python3 -c "print(round($VBM + 28.0, 3))")
COMMON="prefix='si', amass(1)=28.0855, outdir='./', dvscf_dir='./save', nbndsub=18, use_ws=.true., asr_typ='crystal',
  nk1=$NK, nk2=$NK, nk3=$NK, nq1=$NQ, nq2=$NQ, nq3=$NQ"
if [ ! -f epw1.done ]; then
cat > epw1.in <<EOF
&inputepw $COMMON,
  elph=.true., epwwrite=.true., epwread=.false., wannierize=.true., num_iter=10000, dis_win_max=$WIN, dis_froz_max=$FROZ,
  proj(1)='Si:s;p;d', wdata(1)='use_ws_distance = T', wdata(2)='dis_num_iter = 10000', wdata(3)='bands_plot = .true.',
  wdata(4)='begin kpoint_path', wdata(5)='L 0.50 0.00 0.00 G 0.00 0.00 0.00', wdata(6)='G 0.00 0.00 0.00 X 0.50 0.50 0.00',
  wdata(7)='end kpoint_path', nkf1=4, nkf2=4, nkf3=4, nqf1=2, nqf2=2, nqf3=2 /
EOF
log "epw1 (18 Wannier functions, frozen to $FROZ eV)"; $MPI $QE_BIN/epw.x -nk $NP -in epw1.in > epw1.out && touch epw1.done; fi

# 3. Mode-resolved electron self-energy on random fine k points, 16^3 fine q, at 1 K (emission) and 163 K
if [ ! -f epw2.done ]; then
EF=$(python3 -c "print(round($VBM + 0.3, 4))")
cat > epw2.in <<EOF
&inputepw $COMMON,
  elph=.true., epwwrite=.false., epwread=.true., wannierize=.false., elecselfen=.true., iverbosity=3,
  efermi_read=.true., fermi_energy=$EF, fsthick=10.0, nstemp=8, temps=1, 100, 135, 163, 185, 213, 233, 300, degaussw=0.02,
  rand_k=.true., rand_nk=$NKR, nqf1=$NQF, nqf2=$NQF, nqf3=$NQF /
EOF
log "epw2 self-energy ($NKR random k, ${NQF}^3 q, T = 1-300 K)"; $MPI $QE_BIN/epw.x -nk $NP -in epw2.in > epw2.out && touch epw2.done; fi
log "Si hot-carrier EPW done"
