#!/bin/bash
# run_si_epw_soc_gkk.sh (2026-12-08): copy of run_si_epw_soc_modes.sh with prtgkk=.true.: EPW prints |g| (meV, averaged over
# degenerate states) for every fine q, initial k, band pair and mode, with both energies and the phonon energy -- the per-transition
# input of a state-to-state Monte Carlo. Huge output: use a few k (KFILE=<file in filkf format>) and a coarse fine-q grid.
#   KFILE=... SOC_DIR=Si_soc_qp KMAX=0.22 QMAX=0.62 FST=0.25 NQF=24 DEG=0.0025 TAG=gkk_proto bash dft/Si_epw/run_si_epw_soc_gkk.sh 3
# MODE-RESOLVED low-energy linewidths (2026-12-07): identical to run_si_epw_soc_conv.sh (copied, so jobs running that script are not
# disturbed) plus iverbosity=3, which makes EPW write Im Sigma per phonon branch (linewidth.elself.<T>K: ik ibnd E imode ImSigma).
# Why: the full-band MC splits the EPW total rate into optical and acoustic parts with an optical strength fitted to the total
# rate; the branch-resolved rates (modes 1-3 acoustic, 4-6 optical near Gamma in Si) replace that hand-set split.
# Use a k set reaching above the 63 meV optical-emission threshold, e.g. KMAX=0.22 (heavy holes to ~120 meV), FST=0.25, QMAX=0.62:
#   SOC_DIR=Si_soc_qp KMAX=0.22 QMAX=0.62 FST=0.25 NQF=48 DEG=0.0025 TAG=q48_k22_modes bash dft/Si_epw/run_si_epw_soc_modes.sh 16
# The output format differs from the plain runs: read it with hole_field_mc_fullband.py LW_MODES=<run dir>, never as LW_CONV.
# ---- original header of run_si_epw_soc_conv.sh follows ----
# Convergence of the SOC hole linewidths near Gamma that feed the full-band hole MC (2026-12-04).
# Why: the production linewidths (run_si_epw_soc.sh (b): 32^3 fine q, Gaussian 5 meV) are under-resolved at 135-185 K: a thermal
# hole has k ~ 0.034 (2 pi/a) while a 32^3 q step is ~0.054 (2 pi/a), so the intravalley acoustic scattering spans 1-2 q points and
# the grid's energy spacing near the thermal k (~35 meV) exceeds the smearing and kT. The uncalibrated MC mobility is ~1.6x the
# measured one (RATE_SCALE 1.6 is the empirical fix this campaign is meant to remove).
# This runs the self-energy on a LOW-ENERGY k set (32 directions x 16 radii, |k| <= 0.10 2pi/a, E <~ 0.1 eV heavy holes) with a
# narrow window (fsthick; EPW's q-window then keeps only the q that connect to states inside it) at a chosen fine q grid and
# smearing, on an existing coarse-grid EPW setup (SOC_DIR, default Si_soc: coarse 8^3 k / 4^3 q).
# QMAX (2pi/a, optional): keep only the fine-grid q with |q| <= QMAX (minimum image), weight 1/NQF^3 each, via filqf. Exact for this
# k set: every state in the window lies within |k| <= 0.283 (heavy hole at 0.2 eV, from the Wannier bands) and the initial k are
# <= KMAX, so no q beyond KMAX + 0.283 connects two of them (KMAX 0.14 -> QMAX 0.45). EPW uses the filqf weights as given (grid.f90 loadqmesh_serial only warns that
# they do not sum to 1). Saves the hours-long q-window scan over the full grid (smoke test: scan ~0.2 s per q per 128 k; q loop
# ~17 rank-s per selected q).
#   NQF=48 DEG=0.0025 FST=0.20 [QMAX=0.42] [SOC_DIR=Si_soc] bash dft/Si_epw/run_si_epw_soc_conv.sh [NP]
# KMAX (2pi/a, default 0.10): radius of the low-energy k set (0.14 reaches heavy holes at ~65 meV).
# EIG_READ=1: G0W0-corrected setup (SOC_DIR=Si_soc_gw from run_si_epw_soc_gw.sh): eig_read, window centred on the GW VBM.
# Output: $DMT_WORK/epw/$SOC_DIR/run_conv_q<NQF>_d<DEG>[_sq]/linewidth.elself.{135,185}.000K
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1   # MPI ranks only; unset -> 129 OpenMP threads per rank (load CRIT 14:34)
NP=${1:-16}; NQF=${NQF:-48}; DEG=${DEG:-0.0025}; FST=${FST:-0.20}
W=$DMT_WORK/epw/${SOC_DIR:-Si_soc}; cd $W
[ -f epw1.done ] || { echo "no Wannierized setup in $W (run run_si_epw_soc.sh with SOC_STEPS='' first)"; exit 1; }
QMAX=${QMAX:-}
TAG=${TAG:-q${NQF}_d${DEG}${QMAX:+_sq}}; R=run_conv_$TAG
[ -f $R/done ] && { echo "$R done"; exit 0; }
read VBM CBM < <(grep "highest occupied, lowest unoccupied" nscf.out | tail -1 | awk '{print $(NF-1), $NF}')
if [ -n "${EIG_READ:-}" ]; then                                 # GW setup (run_si_epw_soc_gw.sh): window around the GW VBM
  VBM=$(python3 -c "import json; print(round($VBM + json.load(open('si_gw_eig.json'))['vbm_shift_eV'], 5))"); EIGL="eig_read=.true.,"
else EIGL=""; fi
NK=$(grep -o "nk1=[0-9]*" epw1.in | head -1 | cut -d= -f2); NQ=$(grep -o "nq1=[0-9]*" epw1.in | head -1 | cut -d= -f2)
mkdir -p $R; cd $R
KMAX=${KMAX:-0.10} python3 - > kgamma_low.txt <<'PYEOF'
import os
import numpy as np
n = 32; i = np.arange(n) + 0.5; phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
dirs = np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)
ks = [r * d for r in float(os.environ['KMAX']) * (np.arange(1, 17) / 16.0) ** 1.5 for d in dirs]
print(f'{len(ks)} cartesian')
for k in ks:
    print(f'{k[0]:.8f} {k[1]:.8f} {k[2]:.8f} {1.0 / len(ks):.10f}')
PYEOF
if [ -n "${KFILE:-}" ]; then cp "$KFILE" kgamma_low.txt; fi    # explicit initial states (prototype)
QLINE="nqf1=$NQF, nqf2=$NQF, nqf3=$NQF"
if [ -n "$QMAX" ]; then
  NQF=$NQF QMAX=$QMAX python3 - > qsmall.txt <<'PYEOF'
import itertools, os
import numpy as np
N, qmax = int(os.environ['NQF']), float(os.environ['QMAX'])
b = np.array([[-1, -1, 1], [1, 1, 1], [-1, 1, -1]], float)    # fcc reciprocal vectors (2pi/a), QE ibrav=2
i = np.arange(N) / N; c = np.stack(np.meshgrid(i, i, i, indexing='ij'), -1).reshape(-1, 3)
best = np.full(len(c), np.inf); qbest = np.zeros((len(c), 3))
for s in itertools.product((-1, 0, 1), repeat=3):              # minimum image
    q = (c - np.array(s)) @ b; n = np.linalg.norm(q, axis=1); m = n < best; best[m] = n[m]; qbest[m] = q[m]
keep = best <= qmax + 1e-9
print(f'{keep.sum()} cartesian')
for q in qbest[keep]:
    print(f'{q[0]:.10f} {q[1]:.10f} {q[2]:.10f} {1.0 / N ** 3:.6e}')
PYEOF
  QLINE="filqf='qsmall.txt'"; echo "small-q set: $(head -1 qsmall.txt | cut -d' ' -f1) of $((NQF**3)) q (|q| <= $QMAX)"
fi
for f in ../crystal.fmt ../ksdata.fmt ../epwdata.fmt ../vmedata.fmt ../dmedata.fmt ../wigner.fmt ../si.epmatwp ../si.ukk ../si.save ../save; do [ -e "$f" ] && ln -sf "$f" .; done
cat > epw.in <<EOI
&inputepw prefix='si', amass(1)=28.0855, outdir='./', dvscf_dir='./save', nbndsub=16, use_ws=.true., asr_typ='crystal',
  nk1=$NK, nk2=$NK, nk3=$NK, nq1=$NQ, nq2=$NQ, nq3=$NQ,
  elph=.true., epwwrite=.false., epwread=.true., wannierize=.false., elecselfen=.true., $EIGL iverbosity=3, prtgkk=.true.,
  efermi_read=.true., fermi_energy=$VBM, fsthick=$FST, nstemp=2, temps=135, 185, degaussw=$DEG,
  filkf='kgamma_low.txt', $QLINE /
EOI
echo "[$(date -u +%F' '%T)] EPW linewidths $TAG in $W (coarse ${NK}^3 k / ${NQ}^3 q, 512 k, fsthick $FST)"
$DMT_MPIRUN -x OMP_NUM_THREADS -x OPENBLAS_NUM_THREADS -x MKL_NUM_THREADS -n $NP $QE_BIN/epw.x -nk $NP -in epw.in > epw.out
grep -q "Error in routine" epw.out && { echo "EPW error, see $W/$R/epw.out"; exit 1; }
grep -E "We only need to compute|EPW  *:" epw.out | tail -2
touch done
