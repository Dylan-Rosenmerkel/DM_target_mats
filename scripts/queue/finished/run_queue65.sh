#!/bin/bash
# Queue 65 (2026-12-09, user: "Start building this pipeline [interfaces / buffer stacks SrSn2As2 -> Si] and testing it"):
# DFT band-offset validation of research/interfaces/dft/qe_offset.py on Si/Ge (001) (8+8 ML superlattice, PBE, PseudoDojo NC,
# 80 Ry, 2 ranks at nice 5 next to queue 22). Every pw.x step is checkpointed (*.done), so a relaunch resumes.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
export IFX_PSEUDO=$DMT_WORK/interfaces/pseudo
L=$DMT_WORK/queue65.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
if [ ! -f $IFX_PSEUDO/Si.upf ]; then
  mkdir -p $IFX_PSEUDO && cd $IFX_PSEUDO && curl -sS -L --retry 3 -o pd.tgz https://www.pseudo-dojo.org/pseudos/nc-sr-04_pbe_standard_upf.tgz \
    && tar xzf pd.tgz && log "PseudoDojo PBE standard downloaded" || { log "pseudo download FAILED"; exit 1; }
  cd $DMT_REPO
fi
W=$DMT_WORK/interfaces/SiGe001
if [ ! -f $W/offset.json ]; then
  log "Si/Ge (001) offset"
  mkdir -p $W
  nice -n 5 python research/interfaces/dft/qe_offset.py --A Si --B Ge --nA 8 --nB 8 --np 2 --work $W >> $L 2>&1 \
    && log "Si/Ge done: $(python -c "import json;print(round(json.load(open('$W/offset.json'))['dEv'],3))") eV" || { log "Si/Ge FAILED"; exit 1; }
fi
# (user 2026-12-10: "Should be 100 Si. Then we can try to calculate the transport across"): ballistic T(E) with pwcond.x
if [ ! -f $W/transmission.json ]; then
  log "Si/Ge (001) ballistic transmission (pwcond)"
  nice -n 5 python research/interfaces/dft/qe_transmission.py --A Si --B Ge --work $W --np 2 >> $L 2>&1 \
    && log "Si/Ge transmission done" || log "Si/Ge transmission FAILED"
fi
log "queue 65 finished"
