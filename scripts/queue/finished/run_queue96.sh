#!/bin/bash
# Queue 96 (2026-12-26), after queue 95: chalcopyrite CuFeS2 on GaP, a 0.5 eV absorber only 2.6 % smaller than Si (research/interfaces/README.md, section 4, item 0).
# First zinc (and copper as a test: known to sit between the atoms as a donor) as charged interstitials; the other dopants after CuFeS2.
# PBE+U, antiferromagnetic: own lattice and U scan (minutes), strained bulk and GaP, then the 32-atom (110) superlattice (hours).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue96.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO || exit 1
until tail -n1 $DMT_WORK/queue95.log 2>/dev/null | grep -q "queue 95 finished"; do sleep 120; done
while pgrep -f "python .*(gap_si_neutral|cufes2|qe_mixed001|interface_states|solubility|cugas2).py" >/dev/null; do sleep 10; done     # a run left over from a re-ordered queue
charged(){ for X in "$@"; do
  python -c "import json,sys;sys.exit(0 if 'intq_$X' in json.load(open('research/deep_acceptors/results/solubility.json')) else 1)" 2>/dev/null && continue
  log "charged interstitial $X"
  nice -n 5 python research/deep_acceptors/dft/solubility.py --charged $X --np 4 >> $DMT_WORK/queue96_$X.log 2>&1 && log "charged $X done" || log "charged $X FAILED (see queue96_$X.log)"
  python research/deep_acceptors/dft/solubility.py --summary >> $DMT_WORK/queue96_$X.log 2>&1
done; }
charged Zn Cu
cufes2(){ for S in "$@"; do
  python -c "import json,sys;r=json.load(open('research/interfaces/results/dft_cufes2.json'));sys.exit(0 if {'own':'U' in r,'str':'GaP' in r,'sl':'offset' in r,'hyb':'shift' in r.get('hyb',{}),'c001':'offset' in r.get('c001',{}),'c001_90':'offset' in r.get('c001',{}).get('ecut90',{}),'full':'offset' in r.get('full',{}),'lift':'states' in r.get('lift',{}),'states':'states' in r.get('full',{})}['$S'] else 1)" 2>/dev/null && continue
  log "CuFeS2 stage $S"
  nice -n 5 python research/interfaces/dft/cufes2.py --stage $S --np 4 --nk 4 >> $DMT_WORK/queue96_$S.log 2>&1 \
    && log "stage $S done: $(tail -n1 $DMT_WORK/queue96_$S.log | cut -c1-300)" || log "stage $S FAILED (see queue96_$S.log)"
done; }
cufes2 own str sl hyb c001 c001_90 full states
neutral(){ V=$1                                               # GaP/Si(001) contact without a dipole (two transition planes, 80 atoms): is there still a level that catches holes?
  python -c "import json,sys;sys.exit(0 if 'states' in json.load(open('research/interfaces/results/dft_gap_si_neutral.json')).get('$V',{}) else 1)" 2>/dev/null && return
  log "neutral GaP/Si contact $V"
  nice -n 5 python research/interfaces/dft/gap_si_neutral.py --variant $V --np 4 --nk 2 >> $DMT_WORK/queue96_neutral_$V.log 2>&1 \
    && log "neutral contact $V done: $(tail -n1 $DMT_WORK/queue96_neutral_$V.log | cut -c1-300)" || log "neutral contact $V FAILED (see queue96_neutral_$V.log)"
}
alcontact(){                                                     # phosphorus contact with aluminium instead of gallium on the silicon: does the level that catches holes (+0.31 eV with gallium) go down?
  local r=mixed001/GaP_AlP_V M=$DMT_WORK/interfaces/mixed001 D=research/interfaces/dft; mkdir -p $M
  python -c "import json,sys;sys.exit(0 if '$r' in json.load(open('research/interfaces/results/interface_states.json')) else 1)" 2>/dev/null && return
  log "aluminium contact GaP_AlP_V"
  { python -c "import json,sys;sys.exit(0 if 'GaP_AlP_V' in json.load(open('research/interfaces/results/mixed001.json')) else 1)" || nice -n 5 python $D/qe_mixed001.py --X GaP --side V --wet AlP --np 4; } >> $DMT_WORK/queue96_al.log 2>&1 \
    && nice -n 5 python $D/interface_states.py --run $r --np 4 >> $DMT_WORK/queue96_al.log 2>&1 && log "aluminium contact done: $(tail -n1 $DMT_WORK/queue96_al.log | cut -c1-300)" || log "aluminium contact FAILED (see queue96_al.log)"
}
neutral V
alcontact
neutral III
cufes2 lift                                                     # the shift made at the CuFeS2 side by silicon in the last gallium plane
charged Cd Hg Mg
sister(){ local x=$(echo $1 | tr A-Z a-z)                       # which functional places the copper-sulfur valence top? Sister materials of CuFeS2 with a measured offset
  python -c "import json,sys;sys.exit(0 if 'summary' in json.load(open('research/interfaces/results/dft_$x.json')) else 1)" 2>/dev/null && return
  log "$1 test"
  nice -n 5 python research/interfaces/dft/cugas2.py --pair $1 --np 4 --nk 4 >> $DMT_WORK/queue96_$x.log 2>&1 && log "$1 test done: $(tail -n1 $DMT_WORK/queue96_$x.log | cut -c1-300)" || log "$1 test FAILED (see queue96_$x.log)"
}
sister CuGaS2
charged Be
sister CuInS2
log "queue 96 finished"
