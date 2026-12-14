#!/bin/bash
# Queue 76 (2026-12-14; user: "The sims plateaus at the end, in the silicon after the polysilicon layer. Calculate these from
# first principles and make no mistakes."). First-principles inputs to the PCC back contact.
# Phase A: phosphorus-vacancy cluster energetics in 64-site Si cells (PBE, PseudoDojo NC, 40 Ry, 2x2x2 shifted k) for the
# electrically active P fraction of the 3e20 cm^-3 plateau: P_s+, V (+,0,-,2-), P_nV n=1-4 (+,0,-), nearest- and second-
# neighbour P pairs and the Chadi donor-pair start (research/pcc_firstprinciples/dft/p_defects.py), plus the PBE dielectric
# constant for the charged-defect correction. Ordered by importance for n(T): the P4V / P3V / V / E-centre states first.
# Later phases (k-point and cell-size checks, HSE band-gap correction, SiP precipitate reference) are added once phase A's
# cost per relaxation is known. Runs after 75 and before 72, on 3 cores (since 2026-12-14 03:09 UTC: queue 77, the Auger
# calculation, takes the fourth).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue76.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
until tail -n1 $DMT_WORK/queue75.log 2>/dev/null | grep -q "queue 75 finished"; do sleep 120; done
D=research/pcc_firstprinciples/dft
W=$DMT_WORK/pcc_fp
mkdir -p $W
if [ ! -f $W/eps/eps.json ]; then
  log "PBE dielectric constant of Si (DFPT)"
  nice -n 5 bash $D/eps_si.sh $W/eps 3 >> $DMT_WORK/queue76_eps.log 2>&1 \
    && log "eps done: $(python -c "import json;print('eps_inf = %.3f'%json.load(open('$W/eps/eps.json'))['eps_inf'])")" \
    || log "eps FAILED (see queue76_eps.log)"
fi
# name:N:q [k kshift]; the second bulk run (Gamma-centred mesh) gives the VBM eigenvalue.
ITEMS=("bulk:2:0 2 1" "bulk:2:0 2 0"
       "Ps:2:1" "V:2:0" "V:2:-2" "V:2:-1" "P4V:2:0" "P3V:2:-1" "P3V:2:0" "P2V:2:0" "P2V:2:-1" "PV:2:-1" "PV:2:0"
       "DP2:2:0" "DP2:2:-2" "P2nn:2:2" "P2nn:2:0" "P2snn:2:2"
       "P4V:2:1" "P4V:2:-1" "P3V:2:1" "P2V:2:1" "PV:2:1" "V:2:1" "DP2:2:-1")
for it in "${ITEMS[@]}"; do
  set -- $it; item=$1; K=${2:-2}; KS=${3:-1}
  log "pdef $item (k $K shift $KS)"
  out=$(python $D/p_defects.py --run $item --k $K --kshift $KS --np 3 --nk 1 --work $W 2>&1 | tee -a $DMT_WORK/queue76_pdef.log | tail -n1)
  log "  $out"
done
log "queue 76 phase A done"
log "queue 76 finished"
