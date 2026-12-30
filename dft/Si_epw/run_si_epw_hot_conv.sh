#!/bin/bash
# Convergence of the hot-carrier electron-phonon rates used by the ionization cascade (registry item 13,
# docs/theory/dm_bulk_physics_2026-12-17.md sec. 5). Every run computes the mode-resolved self-energy at T = 1 K (emission kernel)
# and T = 135 K on ONE fixed list of random k points (common sample), so differences between runs are physics, not k sampling.
#
#   MODE=variant (default): an interpolation run on an existing coarse-grid EPW dataset BASE (epw1.done), in BASE/run_hot_<TAG>
#       with symlinks to the read-only Wannier data (the pattern of run_si_epw_soc_conv.sh). Knobs: NQF (fine q), DEG (smearing, eV).
#       BASE = Si_hot (no SOC, sp3d, 8^3/4^3: the production rates), Si_soc (SOC, sp3, 8^3/4^3), Si_soc_qp (+ dynamical quadrupoles),
#       Si_soc_c6 (SOC, 12^3/6^3). sp3 SOC sets cover the full valence manifold (holes); electrons only to ~2-3 eV above the CBM.
#   MODE=coarse: a new no-SOC coarse mesh NK^3 / NQ^3 with the production recipe (DFPT in $DMT_WORK/epw/Si_q$NQ, then the sp3d
#       18-function Wannierization of run_si_epw_hot.sh in $DMT_WORK/epw/Si_hot_q$NQ), followed by the variant run there.
# usage: TAG=base BASE=Si_hot NQF=16 DEG=0.02 bash dft/Si_epw/run_si_epw_hot_conv.sh NP
#        MODE=coarse NK=12 NQ=6 TAG=base bash dft/Si_epw/run_si_epw_hot_conv.sh NP
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
NP=${1:-8}; TAG=${TAG:?TAG}; MODE=${MODE:-variant}; NQF=${NQF:-16}; DEG=${DEG:-0.02}; NKL=${NKL:-300}
E=$DMT_WORK/epw; PS=$DMT_REPO/dft/Si_epw/pseudo; MPI="$DMT_MPIRUN -n $NP"
log(){ echo "[$(date -u +%F' '%T)] $*"; }
SYS="  ibrav=2, celldm(1)=10.2631, nat=2, ntyp=1, ecutwfc=40"
ATOMS="ATOMIC_SPECIES
  Si 28.0855 Si_ONCV_PBE-1.0.upf
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25"
KL=${KLIST:-$E/conv_klist_${NKL}.txt}                       # KLIST: explicit k list (e.g. the full-band walk grid)
[ -f $KL ] || python3 - $NKL > $KL <<'EOF'
import sys, numpy as np
n = int(sys.argv[1]); r = np.random.default_rng(20261217).random((n, 3))
print(n, 'crystal')
for k in r:
    print(f'{k[0]:.10f} {k[1]:.10f} {k[2]:.10f} {1 / n:.10e}')
EOF

if [ "$MODE" = coarse ]; then
  NK=${NK:?NK}; NQ=${NQ:?NQ}; D=$E/Si_q$NQ; mkdir -p $D; cd $D
  if [ ! -f scf.done ]; then
    printf "&control calculation='scf', prefix='si', pseudo_dir='$PS', outdir='./' /\n&system $SYS /\n&electrons conv_thr=1d-12 /\n$ATOMS\nK_POINTS automatic\n$NK $NK $NK 0 0 0\n" > scf.in
    log "scf $NK^3"; $MPI $QE_BIN/pw.x -nk $NP -in scf.in > scf.out && touch scf.done; fi
  if [ ! -f ph.done ]; then
    printf "phonons\n&inputph prefix='si', outdir='./', fildyn='si.dyn', fildvscf='dvscf', ldisp=.true., epsil=.true., tr2_ph=1d-14,\n  nq1=$NQ, nq2=$NQ, nq3=$NQ, recover=$( [ -d _ph0 ] && echo .true. || echo .false. ) /\n" > ph.in
    log "ph.x $NQ^3"; $MPI $QE_BIN/ph.x -nk $NP -in ph.in > ph.out && touch ph.done; fi
  if [ ! -f q2r.done ]; then printf "&input fildyn='si.dyn', zasr='crystal', flfrc='si.fc' /\n" > q2r.in
    $QE_BIN/q2r.x < q2r.in > q2r.out && touch q2r.done; fi
  [ -d save ] || { log "pp.py"; printf "si\n" | python3 $DMT_OPT/qe/EPW/bin/pp.py > pp.out; }
  VBM=$(grep "highest occupied level" scf.out | tail -1 | awk '{print $NF}')
  H=$E/Si_hot_q$NQ; mkdir -p $H; cd $H
  [ -d save ] || cp -r $D/save .; [ -d si.save ] || cp -r $D/si.save .
  for f in $D/si.dyn* $D/si.fc $D/scf.out; do [ -e $(basename $f) ] || cp $f .; done
  if [ ! -f nscf.done ]; then
    python3 - $NK > kpts.txt <<'EOF'
import sys
n = int(sys.argv[1]); print(n ** 3)
for i in range(n):
    for j in range(n):
        for k in range(n):
            print(f'{i / n:.8f} {j / n:.8f} {k / n:.8f} {1 / n ** 3:.6e}')
EOF
    printf "&control calculation='nscf', prefix='si', pseudo_dir='$PS', outdir='./' /\n&system $SYS, nbnd=40 /\n&electrons conv_thr=1d-12, diago_full_acc=.true. /\n$ATOMS\nK_POINTS crystal\n$(cat kpts.txt)\n" > nscf.in
    log "nscf 40 bands on $NK^3"; $MPI $QE_BIN/pw.x -nk $NP -in nscf.in > nscf.out && touch nscf.done; fi
  FROZ=$(python3 -c "print(round($VBM + 9.0, 3))"); WIN=$(python3 -c "print(round($VBM + 28.0, 3))")
  if [ ! -f epw1.done ]; then
    # WANN_REUSE=1: reuse the finished Wannier gauge (si.ukk) of an interrupted epw1 instead of redoing the ~3.5 h disentanglement
    WZ=.true.; [ "${WANN_REUSE:-0}" = 1 ] && [ -f si.ukk ] && WZ=.false.
    cat > epw1.in <<EOF
&inputepw prefix='si', amass(1)=28.0855, outdir='./', dvscf_dir='./save', nbndsub=18, use_ws=.true., asr_typ='crystal',
  nk1=$NK, nk2=$NK, nk3=$NK, nq1=$NQ, nq2=$NQ, nq3=$NQ,
  elph=.true., epwwrite=.true., epwread=.false., wannierize=$WZ, num_iter=10000, dis_win_max=$WIN, dis_froz_max=$FROZ,
  proj(1)='Si:s;p;d', wdata(1)='use_ws_distance = T', wdata(2)='dis_num_iter = 10000',
  nkf1=4, nkf2=4, nkf3=4, nqf1=2, nqf2=2, nqf3=2 /
EOF
    log "epw1 sp3d (frozen to $FROZ eV)"; $MPI $QE_BIN/epw.x -nk $NP -in epw1.in > epw1.out && touch epw1.done; fi
  BASE=Si_hot_q$NQ
fi

# ---- interpolation run on BASE --------------------------------------------------------------------------------------------
BASE=${BASE:?BASE}; B=$E/$BASE; [ -f $B/epw1.done ] || { echo "no epw1.done in $B"; exit 1; }
NB=$(grep -o "nbndsub=[0-9]*" $B/epw1.in | head -1 | cut -d= -f2)
NKc=$(grep -o "nk1=[0-9]*" $B/epw1.in | head -1 | cut -d= -f2); NQc=$(grep -o "nq1=[0-9]*" $B/epw1.in | head -1 | cut -d= -f2)
SCF=$B/scf.out; [ -f $SCF ] || SCF=$E/Si/scf.out
VBM=$(grep "highest occupied" $SCF | tail -1 | awk '{print $5}')
EF=$(python3 -c "print(round($VBM + 0.3, 4))")
R=$B/run_hot_$TAG; mkdir -p $R; cd $R
for f in ../crystal.fmt ../ksdata.fmt ../epwdata.fmt ../vmedata.fmt ../dmedata.fmt ../wigner.fmt ../si.epmatwp ../si.ukk ../si.save ../save \
         ../quadrupole.fmt ../nscf.out ../scf.out; do [ -e "$f" ] && ln -sf "$f" .; done
cat > epw2.in <<EOF
&inputepw prefix='si', amass(1)=28.0855, outdir='./', dvscf_dir='./save', nbndsub=$NB, use_ws=.true., asr_typ='crystal',
  nk1=$NKc, nk2=$NKc, nk3=$NKc, nq1=$NQc, nq2=$NQc, nq3=$NQc,
  elph=.true., epwwrite=.false., epwread=.true., wannierize=.false., elecselfen=.true., iverbosity=3,
  efermi_read=.true., fermi_energy=$EF, fsthick=10.0, nstemp=2, temps=1, 135, degaussw=$DEG,
  filkf='$KL', nqf1=$NQF, nqf2=$NQF, nqf3=$NQF /
EOF
log "epw2 $BASE/$TAG: ${NKL} fixed k, ${NQF}^3 q, degaussw $DEG, EF $EF (VBM $VBM)"
$MPI $QE_BIN/epw.x -nk $NP -in epw2.in > epw2.out && touch epw2.done
[ -e quadrupole.fmt ] && { grep -q -i "quadrupole" epw2.out && log "quadrupoles used" || { echo "quadrupole.fmt present but not used"; exit 1; }; }
log "done $R"
