#!/bin/bash
# Phonon-assisted (indirect) optical absorption of Si from first principles: QE (PBE, SG15 ONCV) + DFPT + EPW (lindabs, Noffsinger
# et al., PRL 108, 167402 (2012)). Validation step A1 of docs/theory/near_gap_plan_2026-12-02.md: compare alpha(E, T) with the measured
# Si absorption (Rajkanan-Singh-Shewchun, src/analysis/subgap_light.py alpha_rss) at 135 K and 300 K between E_g and ~2.5 eV.
# Why EPW: DFPT couplings obey the acoustic sum rule (GPAW finite-displacement LCAO g does not: HANDOFF queue 29), and lindabs is the
# published method. Every step skips itself if its output exists (container resets).
#   bash dft/Si_epw/run_si_epw.sh [NP]        work dir: $DMT_WORK/epw/Si   (NQ, NK, NKF, NQF, TEMPS, QCHUNKS env overrides)
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
NP=${1:-2}; NQ=${NQ:-4}; NK=${NK:-8}; NKF=${NKF:-16}; NQF=${NQF:-16}
W=$DMT_WORK/epw/Si; mkdir -p $W; cd $W
PS=$DMT_REPO/dft/Si_epw/pseudo
MPI="$DMT_MPIRUN -n $NP"
log(){ echo "[$(date -u +%F' '%T)] $*"; }
SYS="  ibrav=2, celldm(1)=10.2631, nat=2, ntyp=1, ecutwfc=40"
ATOMS="ATOMIC_SPECIES
  Si 28.0855 Si_ONCV_PBE-1.0.upf
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25"

# 1. SCF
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

# 2. DFPT phonons + dvscf on the coarse q grid
if [ ! -f ph.done ]; then
cat > ph.in <<EOF
phonons
&inputph prefix='si', outdir='./', fildyn='si.dyn', fildvscf='dvscf', ldisp=.true., epsil=.true., tr2_ph=1d-14,
  nq1=$NQ, nq2=$NQ, nq3=$NQ, recover=$( [ -d _ph0 ] && echo .true. || echo .false. ) /
EOF
log "ph.x ${NQ}^3"; $MPI $QE_BIN/ph.x -nk $NP -in ph.in > ph.out && touch ph.done; fi
if [ ! -f q2r.done ]; then
printf "&input fildyn='si.dyn', zasr='crystal', flfrc='si.fc' /\n" > q2r.in
$QE_BIN/q2r.x < q2r.in > q2r.out && touch q2r.done; fi
if [ ! -d save ]; then log "collect dvscf (pp.py)"; printf "si\n" | python3 $DMT_OPT/qe/EPW/bin/pp.py > pp.out; fi

# 3. NSCF on the full coarse k grid (EPW needs every k, no symmetry)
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
&system $SYS, nbnd=16 /
&electrons conv_thr=1d-12 /
$ATOMS
K_POINTS crystal
$(cat kpts.txt)
EOF
log nscf; $MPI $QE_BIN/pw.x -nk $NP -in nscf.in > nscf.out && touch nscf.done; fi

# 4. EPW part 1: Wannierize (sp3, 8 bands), g to the Wannier representation
COMMON="prefix='si', amass(1)=28.0855, outdir='./', dvscf_dir='./save', nbndsub=8, use_ws=.true., asr_typ='crystal',
  nk1=$NK, nk2=$NK, nk3=$NK, nq1=$NQ, nq2=$NQ, nq3=$NQ"
if [ ! -f epw1.done ]; then
cat > epw1.in <<EOF
&inputepw $COMMON,
  elph=.true., epwwrite=.true., epwread=.false., wannierize=.true., num_iter=5000, dis_win_max=24, dis_froz_max=9,
  proj(1)='Si:sp3', wdata(1)='use_ws_distance = T', wdata(2)='dis_num_iter = 5000',
  nkf1=4, nkf2=4, nkf3=4, nqf1=2, nqf2=2, nqf3=2 /
EOF
log "epw1 (wannierize)"; $MPI $QE_BIN/epw.x -nk $NP -in epw1.in > epw1.out && touch epw1.done; fi

[ "${SKIP_LINDABS:-0}" = 1 ] && { log "SKIP_LINDABS=1: stop after the Wannierization (used by run_si_epw_holes.sh)"; exit 0; }

# 5. EPW part 2: phonon-assisted absorption at each T, scissored to the measured indirect gap at that T
#    (PBE ONCV indirect gap read from the Wannier-interpolated bands in epw1.out is ~0.6 eV; scissor = Eg(T) - PBE gap)
# PBE gap and mid-gap Fermi level from the nscf run on the full coarse grid ("highest occupied, lowest unoccupied level")
read VBM CBM < <(grep "highest occupied, lowest unoccupied" nscf.out | tail -1 | awk '{print $(NF-1), $NF}')
PBEGAP=${PBEGAP:-$(python3 -c "print(round($CBM - $VBM, 4))")}
EF=$(python3 -c "print(round(($CBM + $VBM) / 2, 4))")
log "PBE grid gap $PBEGAP eV (VBM $VBM, CBM $CBM), Fermi level set mid-gap $EF eV"
for T in ${TEMPS:-135 300}; do
  EG=$(python3 -c "print({135: 1.164, 300: 1.124}[$T])")       # Si indirect gap (Varshni, Bludau et al. 1974), eV
  SC=$(python3 -c "print(round($EG - $PBEGAP, 4))")
  OUT=epw2_T${T}_k${NKF}_q${NQF}
  [ -f $OUT.done ] && continue
QCH=${QCHUNKS:-1}       # >1: split the fine q sum into QCH runs (interleaved points, weight 1/NQF^3 each) that add up; each run is
                        # short enough to survive a container reset (EPW lindabs has no restart file)
if [ "$QCH" -le 1 ]; then
  QLINE="nqf1=$NQF, nqf2=$NQF, nqf3=$NQF"; PARTS=full
else
  mkdir -p $OUT; PARTS=$(seq 0 $((QCH - 1)))
fi
for c in $PARTS; do
  if [ "$c" != full ]; then
    [ -f $OUT/chunk$c.done ] && continue
    python3 -c "
import itertools
N=$NQF; q=[x for i, x in enumerate(itertools.product(range(N), repeat=3)) if i % $QCH == $c]
print(len(q), 'crystal'); [print('%.10f %.10f %.10f %.12e' % (a / N, b / N, d / N, 1.0 / N**3)) for a, b, d in q]" > $OUT/q_chunk$c.txt
    QLINE="filqf='$OUT/q_chunk$c.txt'"; IN=$OUT/chunk$c.in; LOGF=$OUT/chunk$c.out
  else IN=$OUT.in; LOGF=$OUT.out; fi
cat > $IN <<EOF
&inputepw $COMMON,
  elph=.true., epwwrite=.false., epwread=.true., wannierize=.false., lindabs=.true., scissor=$SC,
  efermi_read=.true., fermi_energy=$EF, fsthick=5.5, temps=$T, degaussw=0.05,
  omegamin=0.8, omegamax=3.6, omegastep=0.02, mp_mesh_k=.true.,
  nkf1=$NKF, nkf2=$NKF, nkf3=$NKF, $QLINE /
EOF
  log "epw2 lindabs T=$T K scissor $SC eV (${NKF}^3 k, ${NQF}^3 q, part $c of $QCH)"
  mkdir -p $OUT; rm -f epsilon2_indabs*; $MPI $QE_BIN/epw.x -nk $NP -in $IN > $LOGF
  if [ "$c" = full ]; then for f in epsilon2_indabs*; do [ -f "$f" ] && mv "$f" $OUT/; done
  else mkdir -p $OUT/chunk$c; ls epsilon2_indabs_${T}.0K.dat >/dev/null && mv epsilon2_indabs* $OUT/chunk$c/ && touch $OUT/chunk$c.done; fi
done
if [ "$QCH" -gt 1 ]; then         # sum the parts (all columns but the photon energy), headers kept
  python3 - $OUT $QCH <<'PY'
import glob, os, sys
import numpy as np
out, n = sys.argv[1], int(sys.argv[2])
names = {os.path.basename(f) for f in glob.glob(os.path.join(out, 'chunk0', 'epsilon2_indabs*'))}
for nm in sorted(names):
    parts = [os.path.join(out, f'chunk{c}', nm) for c in range(n)]
    a = [np.loadtxt(f, comments='#') for f in parts]
    tot = a[0].copy(); tot[:, 1:] = sum(x[:, 1:] for x in a)
    head = ''.join(l for l in open(parts[0]) if l.startswith('#'))
    with open(os.path.join(out, nm), 'w') as f:
        f.write(head); np.savetxt(f, tot, fmt='%22.14E')
PY
fi
  touch $OUT.done
done
log "Si EPW done"
