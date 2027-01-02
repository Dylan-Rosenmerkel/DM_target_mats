#!/bin/bash
# Queue 76 (2026-12-14). Planned: phosphorus-vacancy cluster DFT (research/pcc_firstprinciples/dft/p_defects.py) for the
# electrically active P of a 3e20 cm^-3 "plateau" inside the Si. CANCELLED the same day, before it started: the 3e20 SIMS plateau
# is the inner poly (user: "that plateau is the polysilicon, anything after it is the silicon and the phos that diffuses into the
# silicon"), so the Si holds only the diffusion tail, and an activation ceiling even at 1e20 cm^-3 moves the Fe-55 collection
# depths by < 0.01 um (research/pcc_firstprinciples/activation_sensitivity.py). The DFT driver stays in the repo, unused.
# Kept as a no-op so that the chain 75 -> 76 -> 72 keeps its order: it finishes as soon as queue 75 has.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"
L=$DMT_WORK/queue76.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
until tail -n1 $DMT_WORK/queue75.log 2>/dev/null | grep -q "queue 75 finished"; do sleep 120; done
log "queue 76 cancelled 2026-12-14 (P activation does not affect the PCC once the SIMS plateau is the poly): nothing to run"
log "queue 76 finished"
