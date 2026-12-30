#!/bin/bash
# Queue 79 (2026-12-14, user: "only Si(100) ... we need to do a wider screening of materials asap"). The tier-0 wide screen
# (research/interfaces/scripts/wide_screen.py) ranks In-rich InGaAs and HgCdTe (x ~ 0.6-0.7) first: their gaps can straddle
# Si's valence-band top. Both rest on the electron-affinity rule, which missed InAs by 0.23 eV. This queue puts them on the
# explicit-interface footing of the Si | InAs result: nonpolar (110) superlattices, natural offsets chained from the existing
# Si | AlAs and AlAs | InAs legs (transitivity ~0.05-0.1 eV per leg):
#   AlAs | GaAs (lattice-matched)      -> Si | GaAs, and InGaAs between GaAs and InAs
#   InAs | ZnTe (0.8 %)                -> ZnTe
#   ZnTe | CdTe (6 %)                  -> CdTe
#   CdTe | HgTe (0.3 %; HgTe semimetal in PBE: cold-smearing fallback) -> HgTe, and HgCdTe between them
# 4 + 4 cells, mean in-plane lattice, relax capped (matched pairs 4 steps, ZnTe|CdTe 8). Runs after queue 78, before 71.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue79.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue78.log 2>/dev/null | grep -q "queue 78 finished"; do sleep 120; done
summ(){ python -c "import json;r=json.load(open('$1/offset.json'));print('natural %.3f strained %.3f core-route %.3f (PBE, no SOC; flatness %.3f/%.3f; band overlap %+.2f eV%s)'%(r['dEv'],r['dEv_strained'],r['dEv_core_route'],r['flat_A'],r['flat_B'],r['band_overlap'],', BROKEN GAP' if r['broken_gap'] else ''))"; }
# II-VI pairs (576 electrons, 32 atoms): -nk 2 hit the 15 GB limit (OOM 2026-12-15 18:40), so one pool
for pair in "AlAs GaAs 2 4" "InAs ZnTe 2 4" "CdTe HgTe 1 4" "ZnTe CdTe 1 8"; do
  set -- $pair; A=$1; B=$2; NK=$3; MS=$4
  W=$DMT_WORK/interfaces/${A}${B}110_mean
  [ -f $W/offset.json ] && continue
  log "$A | $B (110) superlattice (4+4 cells, mean in-plane lattice, relax cap $MS)"
  nice -n 5 python research/interfaces/dft/qe_offset.py --A $A --B $B --orientation 110 --apar mean --nA 4 --nB 4 --np 4 \
      --nk $NK --fthr 1d-3 --max-steps $MS --work $W >> $DMT_WORK/queue79_${A}${B}.log 2>&1 \
    && log "$A|$B done: dEv($B-$A) $(summ $W)" \
    || log "$A|$B FAILED (see queue79_${A}${B}.log)"
done
log "queue 79 finished"
