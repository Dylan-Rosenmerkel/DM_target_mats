#!/bin/bash
# Queue 68 (2026-12-10, user: "working on these interfacial dft calculations"): explicit Si(111)-H | layered-absorber
# interfaces (PBE + D3, absorber relaxed on frozen Si), interface dipole D from INT / X-only / Si-only lineups
# (research/interfaces/dft/qe_vdw_interface.py). Starts after queue 67 (same 4 cores).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
export OMP_NUM_THREADS=1
L=$DMT_WORK/queue68.log; log(){ echo "[$(date -u +%F' '%T)] $*" >> $L; }
cd $DMT_REPO
# 2026-12-12: queue 72 (Si(001)-H reference, ideal InAs) and queue 74 (SrSn2As2 slab rerun) now run between 67 and 68
until tail -n1 $DMT_WORK/queue74.log 2>/dev/null | grep -q "queue 74 finished"; do sleep 120; done
W=$DMT_WORK/interfaces/vdw
cd research/interfaces/dft
for m in Bi2Se3 Bi2Te3; do
  [ -f $W/$m/dipole.json ] && continue
  # 78-atom Bi2Te3 cell: a D3 relaxation would take days; use the relaxed Bi2Se3 H...Se distance + 0.2 A (Te vs Se radius)
  G=""; [ $m = Bi2Te3 ] && G="--gap $(python -c "import json;print(round(json.load(open('$W/Bi2Se3/dipole.json'))['gap_H_to_X_A']+0.2,2))" 2>/dev/null || echo 2.9)"
  log "$m | Si(111)-H interface $G"
  nice -n 5 python qe_vdw_interface.py --mat $m --work $W --np 4 $G >> $DMT_WORK/queue68_$m.log 2>&1 \
    && log "$m done: D = $(python -c "import json;print(round(json.load(open('$W/$m/dipole.json'))['dipole_D_eV'],3))") eV" \
    || log "$m FAILED (see queue68_$m.log)"
done
log "queue 68 finished"
