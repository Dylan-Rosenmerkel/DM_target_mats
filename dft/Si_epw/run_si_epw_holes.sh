#!/bin/bash
# Hole transport in Si at 135 and 185 K from first principles (QE + DFPT + EPW), for the lateral diffusion of holes in CCDs.
# EPW gives (a) the low-field hole mobility (SERTA + iterative BTE),
# validated against the measured mu_h(T), and (b) the hole e-ph scattering rates (linewidths) of valence states within 0.5 eV of the
# VBM, which drive a field Monte Carlo (next step, src/analysis/hole_field_mc.py) for the transverse diffusion and mobility at the
# CCD fields (0.6-1.4 kV/cm) -> kappa(E, T) from first principles.
# Reuses dft/Si_epw/run_si_epw.sh (scf, DFPT NQ^3, nscf NK^3, sp3 Wannierization) with SKIP_LINDABS=1. Every step skips itself when done.
#   bash dft/Si_epw/run_si_epw_holes.sh [NP]      work dir: $DMT_WORK/epw/Si     (NKF, NQF, NKR, NQS env overrides)
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
NP=${1:-16}; NQ=${NQ:-4}; NK=${NK:-8}; NKF=${NKF:-40}; NQF=${NQF:-40}; NKR=${NKR:-3000}; NQS=${NQS:-32}
log(){ echo "[$(date -u +%F' '%T)] $*"; }
SKIP_LINDABS=1 NQ=$NQ NK=$NK bash $DMT_REPO/dft/Si_epw/run_si_epw.sh $NP
W=$DMT_WORK/epw/Si; cd $W
MPI="$DMT_MPIRUN -n $NP"
COMMON="prefix='si', amass(1)=28.0855, outdir='./', dvscf_dir='./save', nbndsub=8, use_ws=.true., asr_typ='crystal',
  nk1=$NK, nk2=$NK, nk3=$NK, nq1=$NQ, nq2=$NQ, nq3=$NQ"
read VBM CBM < <(grep "highest occupied, lowest unoccupied" nscf.out | tail -1 | awk '{print $(NF-1), $NF}')
log "VBM $VBM eV, CBM $CBM eV (PBE, coarse grid)"

# (a) low-field hole mobility, 1e13 holes/cm^3 (nondegenerate), SERTA + iterative BTE, Wannier velocities
OUT=epw_hmob_k${NKF}_q${NQF}
if [ ! -f $OUT.done ]; then
cat > $OUT.in <<EOI
&inputepw $COMMON,
  elph=.true., epwwrite=.false., epwread=.true., wannierize=.false.,
  scattering=.true., scattering_serta=.true., int_mob=.false., carrier=.true., ncarrier=1.0E13,
  iterative_bte=.true., mob_maxiter=200, nstemp=2, temps=135, 185, restart=.true., restart_step=2000,
  efermi_read=.false., fsthick=0.4, degaussw=0.0, mp_mesh_k=.true., vme='wannier',
  nkf1=$NKF, nkf2=$NKF, nkf3=$NKF, nqf1=$NQF, nqf2=$NQF, nqf3=$NQF /
EOI
log "epw hole mobility (${NKF}^3 k, ${NQF}^3 q, T = 135, 185 K)"
$MPI $QE_BIN/epw.x -nk $NP -in $OUT.in > $OUT.out && touch $OUT.done
fi

# (b) hole linewidths Im Sigma(e, k) for valence states within 0.5 eV below the VBM, random fine k, NQS^3 q, T = 135, 185 K
OUT=epw_hlw_r${NKR}_q${NQS}
if [ ! -f $OUT.done ]; then
cat > $OUT.in <<EOI
&inputepw $COMMON,
  elph=.true., epwwrite=.false., epwread=.true., wannierize=.false., elecselfen=.true.,
  efermi_read=.true., fermi_energy=$VBM, fsthick=0.5, nstemp=2, temps=135, 185, degaussw=0.01,
  rand_k=.true., rand_nk=$NKR, nqf1=$NQS, nqf2=$NQS, nqf3=$NQS /
EOI
log "epw hole linewidths ($NKR random k, ${NQS}^3 q, T = 135, 185 K)"
$MPI $QE_BIN/epw.x -nk $NP -in $OUT.in > $OUT.out && touch $OUT.done
fi
log "Si EPW holes done"
