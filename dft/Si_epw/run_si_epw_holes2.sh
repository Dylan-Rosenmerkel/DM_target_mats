#!/bin/bash
# Follow-up of run_si_epw_holes.sh (2026-12-03). That run's mobility used ncarrier = +1e13, which in EPW is ELECTRONS (ncarrier < 0 =
# valence band); its electron IBTE mobility at 40^3 k/q (27,980 / 14,538 cm^2/Vs at 135 / 185 K) is ~2.8-3x the measured lattice
# mobility (~10,000 / ~4,700), most likely under-converged at low T. Its random-k hole linewidths have only ~2 states within 50 meV of
# the VBM, where holes are at 135 K. This script:
#  (a) hole mobility at 40^3 k/q, ncarrier = -1e13, SERTA + IBTE, 135 and 185 K;
#  (b) hole linewidths on a k list concentrated near Gamma (30 shells |k| <= 0.15 x 2pi/a, 64 directions; ~0-0.3 eV below the VBM),
#      135 and 185 K, 32^3 fine q: input of the hole field Monte Carlo (src/analysis/hole_field_mc.py);
#  (c) convergence: electron and hole mobility at 60^3 k/q (the longest step).
# Reuses the Wannier/e-ph data of $DMT_WORK/epw/Si. Steps skip themselves when done.   bash dft/Si_epw/run_si_epw_holes2.sh [NP]
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
NP=${1:-16}; NQ=${NQ:-4}; NK=${NK:-8}
W=$DMT_WORK/epw/Si; cd $W
MPI="$DMT_MPIRUN -n $NP"
log(){ echo "[$(date -u +%F' '%T)] $*"; }
COMMON="prefix='si', amass(1)=28.0855, outdir='./', dvscf_dir='./save', nbndsub=8, use_ws=.true., asr_typ='crystal',
  nk1=$NK, nk2=$NK, nk3=$NK, nq1=$NQ, nq2=$NQ, nq3=$NQ"
read VBM CBM < <(grep "highest occupied, lowest unoccupied" nscf.out | tail -1 | awk '{print $(NF-1), $NF}')
mob(){   # mob TAG NCARRIER NKQ
  local OUT=epw_mob_$1_k$3; [ -f $OUT.done ] && return 0
  cat > $OUT.in <<EOI
&inputepw $COMMON,
  elph=.true., epwwrite=.false., epwread=.true., wannierize=.false.,
  scattering=.true., scattering_serta=.true., int_mob=.false., carrier=.true., ncarrier=$2,
  iterative_bte=.true., mob_maxiter=200, nstemp=2, temps=135, 185, restart=.true., restart_step=2000,
  efermi_read=.false., fsthick=0.4, degaussw=0.0, mp_mesh_k=.true., vme='wannier',
  nkf1=$3, nkf2=$3, nkf3=$3, nqf1=$3, nqf2=$3, nqf3=$3 /
EOI
  log "epw mobility $1 (ncarrier $2, $3^3 k/q, 135/185 K)"
  mkdir -p run_$OUT && (cd run_$OUT && for f in ../crystal.fmt ../epwdata.fmt ../vmedata.fmt ../dmedata.fmt ../wigner.fmt ../si.epmatwp ../si.ukk ../si.save ../save; do [ -e "$f" ] && ln -sf "$f" .; done
    $MPI $QE_BIN/epw.x -nk $NP -in ../$OUT.in > ../$OUT.out) && touch $OUT.done
}
mob holes -1.0E13 40
# (b) Gamma-region hole linewidths
OUT=epw_hlw_gamma
if [ ! -f $OUT.done ]; then
python3 - <<'PYEOF'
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
log "epw hole linewidths near Gamma (1920 k, 32^3 q, 135/185 K)"
mkdir -p run_$OUT && cp kgamma.txt run_$OUT/ && (cd run_$OUT && for f in ../crystal.fmt ../epwdata.fmt ../vmedata.fmt ../dmedata.fmt ../wigner.fmt ../si.epmatwp ../si.ukk ../si.save ../save; do [ -e "$f" ] && ln -sf "$f" .; done
  $MPI $QE_BIN/epw.x -nk $NP -in ../$OUT.in > ../$OUT.out) && touch $OUT.done
fi
mob elec 1.0E13 60
mob holes -1.0E13 60
log "Si EPW holes2 done"
