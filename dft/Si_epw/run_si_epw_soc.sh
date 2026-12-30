#!/bin/bash
# Si hole transport WITH spin-orbit coupling (2026-12-03). Why: the scalar-relativistic EPW hole mobility at 40^3 k/q
# (run_si_epw_holes2.sh (a)) is 990 / 640 cm^2/Vs at 135 / 185 K, ~2.7x below the measured ~2,700 at 135 K. The Si valence-band top
# (heavy/light holes + split-off band 44 meV below) is shaped by SOC, and SOC is known to matter for the Si hole mobility
# (Ponce, Margine, Giustino, PRB 97, 121201 (2018)). Same pipeline as run_si_epw.sh, fully relativistic:
#   pseudo   SG15 ONCV PBE FR-1.1 (Hamann; quantum-simulation.org), noncolin + lspinorb, ecutwfc 40 Ry
#   grids    coarse k 8^3, q 4^3 (as the scalar runs, for a like-for-like comparison)
#   steps    scf -> ph.x (4^3 q, dvscf) -> q2r -> pp.py -> nscf (8^3 full grid, 32 bands) -> EPW Wannierization (16 spinor sp3
#            Wannier functions; EPW writes spinors = .true. itself for noncolin) -> (a) hole mobility 40^3 k/q, 135/185 K, SERTA + IBTE
#            -> (b) hole linewidths near Gamma (same 1920-k set as run_si_epw_holes2.sh (b), 32^3 q) for hole_field_mc.py
# Work dir $DMT_WORK/epw/Si_soc. Every step skips itself if its .done mark exists. Expect ~4-8x the scalar cost (2x bands, spinors).
#   bash dft/Si_epw/run_si_epw_soc.sh [NP]      SOC_STEPS='a b' (default) | 'a' | 'b' | '' (setup only): (a) and (b) can run as
#   separate parallel jobs after a setup-only job (each skips the setup steps once their .done marks exist).
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
NP=${1:-24}; NQ=${NQ:-4}; NK=${NK:-8}; STEPS=" ${SOC_STEPS-a b} "
W=$DMT_WORK/epw/${SOC_DIR:-Si_soc}; mkdir -p $W; cd $W     # SOC_DIR: coarse-grid convergence copies (2026-12-04)
PS=$DMT_REPO/dft/Si_epw/pseudo
MPI="$DMT_MPIRUN -n $NP"
log(){ echo "[$(date -u +%F' '%T)] $*"; }
SYS="  ibrav=2, celldm(1)=10.2631, nat=2, ntyp=1, ecutwfc=40, noncolin=.true., lspinorb=.true."
ATOMS="ATOMIC_SPECIES
  Si 28.0855 Si_ONCV_PBE_FR-1.1.upf
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25"

if [ ! -f scf.done ]; then
cat > scf.in <<EOF
&control calculation='scf', prefix='si', pseudo_dir='$PS', outdir='./' /
&system $SYS /
&electrons conv_thr=1d-12 /
$ATOMS
K_POINTS automatic
$NK $NK $NK 0 0 0
EOF
log scf; $MPI $QE_BIN/pw.x -nk $NP -in scf.in > scf.out && touch scf.done; fi

if [ ! -f ph.done ]; then
cat > ph.in <<EOF
phonons
&inputph prefix='si', outdir='./', fildyn='si.dyn', fildvscf='dvscf', ldisp=.true., epsil=.true., tr2_ph=1d-14,
  nq1=$NQ, nq2=$NQ, nq3=$NQ, recover=$( [ -d _ph0 ] && echo .true. || echo .false. ) /
EOF
log "ph.x ${NQ}^3 (SOC)"; $MPI $QE_BIN/ph.x -nk $NP -in ph.in > ph.out && touch ph.done; fi
if [ ! -f q2r.done ]; then
printf "&input fildyn='si.dyn', zasr='crystal', flfrc='si.fc' /\n" > q2r.in
$QE_BIN/q2r.x < q2r.in > q2r.out && touch q2r.done; fi
if [ ! -d save ]; then log "collect dvscf (pp.py)"; printf "si\n" | python3 $DMT_OPT/qe/EPW/bin/pp.py > pp.out; fi

if [ ! -f nscf.done ]; then
python3 - $NK > kpts.txt <<'EOF'
import sys
n = int(sys.argv[1]); print(n ** 3)
for i in range(n):
    for j in range(n):
        for k in range(n):
            print(f'{i / n:.8f} {j / n:.8f} {k / n:.8f} {1 / n ** 3:.6e}')
EOF
cat > nscf.in <<EOF
&control calculation='nscf', prefix='si', pseudo_dir='$PS', outdir='./' /
&system $SYS, nbnd=32 /
&electrons conv_thr=1d-12 /
$ATOMS
K_POINTS crystal
$(cat kpts.txt)
EOF
log "nscf (SOC, 32 bands)"; $MPI $QE_BIN/pw.x -nk $NP -in nscf.in > nscf.out && touch nscf.done; fi

COMMON="prefix='si', amass(1)=28.0855, outdir='./', dvscf_dir='./save', nbndsub=16, use_ws=.true., asr_typ='crystal',
  nk1=$NK, nk2=$NK, nk3=$NK, nq1=$NQ, nq2=$NQ, nq3=$NQ"
if [ ! -f epw1.done ]; then
cat > epw1.in <<EOF
&inputepw $COMMON,
  elph=.true., epwwrite=.true., epwread=.false., wannierize=.true., num_iter=5000, dis_win_max=24, dis_froz_max=9,
  proj(1)='Si:sp3', wdata(1)='use_ws_distance = T', wdata(2)='dis_num_iter = 5000',
  nkf1=4, nkf2=4, nkf3=4, nqf1=2, nqf2=2, nqf3=2 /
EOF
log "epw1 (wannierize, 16 spinor WFs)"; $MPI $QE_BIN/epw.x -nk $NP -in epw1.in > epw1.out && touch epw1.done; fi
grep -iE "spread|Final State" epw1.out | tail -3 || true

link(){ for f in ../crystal.fmt ../epwdata.fmt ../vmedata.fmt ../dmedata.fmt ../wigner.fmt ../si.epmatwp ../si.ukk ../si.save ../save; do [ -e "$f" ] && ln -sf "$f" .; done; }

epw_ok(){ ! grep -q "Error in routine" "$1"; }   # EPW exits 0 after errore: check the output (2026-12-04)
read VBM CBM < <(grep "highest occupied, lowest unoccupied" nscf.out | tail -1 | awk '{print $(NF-1), $NF}')
# (a) hole mobility, 40^3 k/q (compare: scalar-relativistic 990 / 640 cm^2/Vs; measured ~2,700 at 135 K)
# 2026-12-04: with SOC, EPW's own fine-grid Fermi level came out at 6.67 eV (just below the CBM 6.68; electron count per band
# wrong for noncolin) -> the +-0.4 eV window missed the valence band -> "carrier density is 0". Fermi level now read in:
# VBM + 0.15 eV with fsthick 0.45 -> window VBM-0.30 .. VBM+0.60 eV (as deep into the valence band as the scalar run).
EFH=$(python3 -c "print(round($VBM + 0.15, 4))")
OUT=epw_mob_holes_k40_ef
if [[ "$STEPS" == *" a "* ]] && [ ! -f $OUT.done ]; then
cat > $OUT.in <<EOI
&inputepw $COMMON,
  elph=.true., epwwrite=.false., epwread=.true., wannierize=.false.,
  scattering=.true., scattering_serta=.true., int_mob=.false., carrier=.true., ncarrier=-1.0E13,
  iterative_bte=.true., mob_maxiter=200, nstemp=2, temps=135, 185, restart=.true., restart_step=2000,
  efermi_read=.true., fermi_energy=$EFH, fsthick=0.45, degaussw=0.0, mp_mesh_k=.true., vme='wannier',
  nkf1=40, nkf2=40, nkf3=40, nqf1=40, nqf2=40, nqf3=40 /
EOI
log "epw hole mobility with SOC (40^3 k/q, 135/185 K)"
mkdir -p run_$OUT && (cd run_$OUT && link && $MPI $QE_BIN/epw.x -nk $NP -in ../$OUT.in > ../$OUT.out) && epw_ok $OUT.out && touch $OUT.done
[ -f $OUT.done ] || { log "FAILED: $OUT (see $OUT.out)"; exit 1; }; fi

# (b) hole linewidths near Gamma (same k set as the scalar run) for hole_field_mc.py
OUT=epw_hlw_gamma
if [[ "$STEPS" == *" b "* ]] && [ ! -f $OUT.done ]; then
cp $DMT_WORK/epw/Si/kgamma.txt . 2>/dev/null || python3 - <<'PYEOF'
import numpy as np
n = 64; i = np.arange(n) + 0.5; phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
dirs = np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)
ks = [r * d for r in 0.15 * (np.arange(1, 31) / 30.0) ** 1.5 for d in dirs]
with open('kgamma.txt', 'w') as f:
    f.write(f'{len(ks)} cartesian\n')
    for k in ks:
        f.write(f'{k[0]:.8f} {k[1]:.8f} {k[2]:.8f} {1.0 / len(ks):.10f}\n')
PYEOF
cat > $OUT.in <<EOI
&inputepw $COMMON,
  elph=.true., epwwrite=.false., epwread=.true., wannierize=.false., elecselfen=.true.,
  efermi_read=.true., fermi_energy=$VBM, fsthick=0.6, nstemp=2, temps=135, 185, degaussw=0.005,
  filkf='kgamma.txt', nqf1=32, nqf2=32, nqf3=32 /
EOI
log "epw hole linewidths near Gamma with SOC (1920 k, 32^3 q)"
mkdir -p run_$OUT && cp kgamma.txt run_$OUT/ && (cd run_$OUT && link && $MPI $QE_BIN/epw.x -nk $NP -in ../$OUT.in > ../$OUT.out) && touch $OUT.done; fi
log "Si SOC EPW done"
