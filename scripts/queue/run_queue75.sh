#!/bin/bash
# Queue 75 (2026-12-12): explicit Si | InAs(110) superlattice band offset (research/interfaces/dft/qe_offset.py --orientation 110).
# Why: the ionization-potential route puts the InAs valence band 0.34 eV below Si's (PBE+SOC+HSE), so InAs passes the
# reverse-bias screen only at 10 K; Si/InAs junction experiments (Bjork 2010; Brenneis 2015) put it only 0.02-0.13 eV below,
# which passes at 40 K too. The IP route compares Si(111)-H with clean InAs(110) and has no interface dipole; the superlattice
# lineup has neither problem. (110) is the nonpolar heterovalent interface (equal Si-In and Si-As bonds). Both materials are
# strained to the mean in-plane lattice (11.6 % mismatch) and brought back to equilibrium with the site-potential (core-level
# stand-in) correction; the strained and core-route numbers are kept as a consistency check. 4 + 4 two-layer cells (32 atoms),
# PBE, PseudoDojo NC, 80 Ry, relaxed. SOC and HSE corrections are added afterwards from the bulk runs (ip.json, dft_hse_edges).
# Runs after queue 67, before 72 and 74 (same 4 cores; moved ahead of the slow Si(001)-H relaxation 2026-12-13).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue75.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue67.log 2>/dev/null | grep -q "queue 67 finished"; do sleep 120; done
W=$DMT_WORK/interfaces/SiInAs110_mean
if [ ! -f $W/offset.json ]; then
  log "Si | InAs(110) superlattice (4+4 cells, mean in-plane lattice, relax)"
  nice -n 5 python research/interfaces/dft/qe_offset.py --A Si --B InAs --orientation 110 --apar mean --nA 4 --nB 4 --np 4 \
      --work $W >> $DMT_WORK/queue75_SiInAs.log 2>&1 \
    && log "Si|InAs done: $(python -c "import json;r=json.load(open('$W/offset.json'));print('dEv(InAs-Si) natural %.3f strained %.3f core-route %.3f (PBE, no SOC; flatness %.3f/%.3f)'%(r['dEv'],r['dEv_strained'],r['dEv_core_route'],r['flat_A'],r['flat_B']))")" \
    || log "Si|InAs FAILED (see queue75_SiInAs.log)"
fi
# Validation of the strain correction at full cutoff: A | A with B stretched 3 % along [110] (atoms fixed, so both sides keep
# their strain). The natural offset must vanish; the residual is the error of the site-potential correction (25 Ry test:
# Si -0.004 eV, after replacing the grid-point sphere average, which scattered by +-0.3 eV, with the Fourier form).
for m in Si InAs; do
  V=$DMT_WORK/interfaces/${m}${m}110_c1.03
  [ -f $V/offset.json ] && continue
  log "$m | strained $m validation (cB 1.03, no relax)"
  nice -n 5 python research/interfaces/dft/qe_offset.py --A $m --B $m --orientation 110 --cB-scale 1.03 --nA 3 --nB 3 --np 4 \
      --no-relax --work $V --results $DMT_WORK/interfaces/offset_validation.json >> $DMT_WORK/queue75_val_$m.log 2>&1 \
    && log "$m validation done: $(python -c "import json;r=json.load(open('$V/offset.json'));print('natural %.3f (must be 0), core route %.3f, strained %.3f'%(r['dEv'],r['dEv_core_route'],r['dEv_strained']))")" \
    || log "$m validation FAILED (see queue75_val_$m.log)"
done
log "queue 75 finished"
