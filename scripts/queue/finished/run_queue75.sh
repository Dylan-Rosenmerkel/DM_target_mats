#!/bin/bash
# Queue 75 (2026-12-12, rewritten 2026-12-13): Si | InAs valence-band offset from explicit (110) superlattices
# (research/interfaces/dft/qe_offset.py --orientation 110), bridged through AlAs.
# Why: the ionization-potential route puts the InAs valence band 0.34 eV below Si's (PBE+SOC+HSE), so InAs passes the
# reverse-bias screen only at 10 K; Si/InAs junction experiments (Bjork 2010; Brenneis 2015) put it only 0.02-0.13 eV below,
# which passes at 40 K too. The IP route compares Si(111)-H with clean InAs(110) and has no interface dipole; a superlattice
# lineup does. The direct Si|InAs(110) stack at the mean lattice (first version of this queue) is broken-gap in PBE: strained
# by +6.6 / -5.8 % the gaps are 0.19 / 0.04 eV and the InAs conduction band falls below the Si valence band, so the stack is a
# metal and a fixed-occupation lineup is not meaningful (stopped at relax step 12, 2026-12-13 09:28 UTC). Instead:
#   dEv(InAs - Si) = dEv(AlAs - Si) + dEv(InAs - AlAs)      (natural offsets; transitive to ~0.05-0.1 eV for nonpolar (110))
# AlAs (PBE gap ~1.4 eV) straddles both partners, the mismatches are 4.7 % and 7.7 %, and every run now flags overlapping
# edges. 4 + 4 two-layer cells (32 atoms), PBE, PseudoDojo NC, 80 Ry, relaxed to 1e-3 Ry/bohr or at most 20 ionic steps
# (qe_offset --max-steps; Si|AlAs crawled along a soft mode from step 12, lineup within 0.01 eV). SOC and HSE corrections are
# added by research/interfaces/scripts/si_inas_offset.py from the bulk runs. Then the strain-correction validations
# (A | uniaxially strained A, natural offset must be 0) for Si and AlAs.
# Runs before 76, 72 and 74 (same 4 cores).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue75.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
summ(){ python -c "import json;r=json.load(open('$1/offset.json'));print('natural %.3f strained %.3f core-route %.3f (PBE, no SOC; flatness %.3f/%.3f; band overlap %+.2f eV%s)'%(r['dEv'],r['dEv_strained'],r['dEv_core_route'],r['flat_A'],r['flat_B'],r['band_overlap'],', BROKEN GAP' if r['broken_gap'] else ''))"; }
# Third field: -nk; fourth: ionic-step cap. AlAs|InAs capped at 12 on 2026-12-14 02:25 UTC (core-route lineup unchanged within
# 0.01 eV since step 4, forces in the slow tail) to free the machine for the first-principles PCC calculations (queue 76).
for pair in "Si AlAs 4 20" "AlAs InAs 2 10"; do   # AlAs|InAs cap 12 -> 10 (2026-12-14 06:50 UTC): smeared SCFs ~8 min/iteration, the relax was creeping (~0.01 eV/step), one more step gives a consistent final density
  set -- $pair; A=$1; B=$2; NK=$3; MS=$4
  W=$DMT_WORK/interfaces/${A}${B}110_mean
  [ -f $W/offset.json ] && continue
  log "$A | $B (110) superlattice (4+4 cells, mean in-plane lattice, relax 1e-3)"
  nice -n 5 python research/interfaces/dft/qe_offset.py --A $A --B $B --orientation 110 --apar mean --nA 4 --nB 4 --np 4 \
      --nk $NK --fthr 1d-3 --max-steps $MS --work $W >> $DMT_WORK/queue75_${A}${B}.log 2>&1 \
    && log "$A|$B done: dEv($B-$A) $(summ $W)" \
    || log "$A|$B FAILED (see queue75_${A}${B}.log)"
done
python research/interfaces/scripts/si_inas_offset.py >> $DMT_WORK/queue75_combine.log 2>&1 \
  && log "Si|InAs via AlAs: $(python -c "import json;o=json.load(open('research/interfaces/results/si_inas_offset.json'));print('; '.join('%s: dEv %+.3f inj %+.3f'%(k,v['dEv'],v['inj']) for k,v in o['routes'].items()))")" \
  || log "Si|InAs combination FAILED (see queue75_combine.log)"
# Validation of the strain correction at full cutoff: A | A with B stretched 3 % along [110] (atoms fixed, so both sides keep
# their strain). The natural offset must vanish; the residual is the error of the site-potential correction (25 Ry test:
# Si -0.004 eV after the Fourier form replaced the grid-point sphere average). AlAs instead of InAs: PBE InAs has no gap.
for m in Si AlAs; do
  V=$DMT_WORK/interfaces/${m}${m}110_c1.03
  [ -f $V/offset.json ] && continue
  log "$m | strained $m validation (cB 1.03, no relax)"
  nice -n 5 python research/interfaces/dft/qe_offset.py --A $m --B $m --orientation 110 --cB-scale 1.03 --nA 3 --nB 3 --np 4 \
      --no-relax --work $V --results $DMT_WORK/interfaces/offset_validation.json >> $DMT_WORK/queue75_val_$m.log 2>&1 \
    && log "$m validation done: $(python -c "import json;r=json.load(open('$V/offset.json'));print('natural %.3f (must be 0), core route %.3f, strained %.3f'%(r['dEv'],r['dEv_core_route'],r['dEv_strained']))")" \
    || log "$m validation FAILED (see queue75_val_$m.log)"
done
log "queue 75 finished"
