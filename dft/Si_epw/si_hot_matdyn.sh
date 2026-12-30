#!/bin/bash
# Phonon frequencies of Si on a uniform 8^3 q list (matdyn.x from the DFPT force constants), for the branch-mean phonon energies that
# src/analysis/eph_si.py eval_epw reads from $DMT_WORK/epw/Si_hot/matdyn/si.freq.gp (2026-12-15: this step was missing from
# run_si_epw_hot.sh).
#   bash dft/Si_epw/si_hot_matdyn.sh
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"
W=$DMT_WORK/epw/Si_hot; mkdir -p $W/matdyn; cd $W/matdyn
cp $DMT_WORK/epw/Si/si.fc .
python3 - <<'EOF'
import itertools
n = 8
b = [(-1, -1, 1), (1, 1, 1), (-1, 1, -1)]          # fcc reciprocal vectors (2pi/a), QE ibrav=2
qs = []
for i, j, k in itertools.product(range(n), repeat=3):
    q = [(i * b[0][c] + j * b[1][c] + k * b[2][c]) / n for c in range(3)]
    qs.append(q)
with open('matdyn.in', 'w') as f:
    f.write("&input asr='crystal', amass(1)=28.0855, flfrc='si.fc', flfrq='si.freq', q_in_band_form=.false. /\n")
    f.write(f"{len(qs)}\n")
    for q in qs:
        f.write(f"{q[0]:.8f} {q[1]:.8f} {q[2]:.8f}\n")
EOF
$QE_BIN/matdyn.x < matdyn.in > matdyn.out
test -s si.freq.gp && echo "matdyn done: $(wc -l < si.freq.gp) q points"
