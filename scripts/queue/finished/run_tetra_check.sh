#!/bin/bash
# Si tetrahedron vs eta -> 0 at 3 q points (replaces the full tetrahedron response, > 2 h per q); last in queue 5
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
until grep -qE "scs_soc (done|FAILED)" $DMT_WORK/queue5.log 2>/dev/null && grep -qE "gaas_newmat3 (done|FAILED)" $DMT_WORK/queue5.log; do sleep 60; done
cd $DMT_REPO/src/analysis; export OMP_NUM_THREADS=1
if mpiexec --allow-run-as-root -n 4 gpaw python tetra_check.py > $DMT_WORK/queue5_tetra_check.log 2>&1; then echo "[$(date -u +%T)] tetra_check done" >> $DMT_WORK/queue5.log
else echo "[$(date -u +%T)] tetra_check FAILED (see $DMT_WORK/queue5_tetra_check.log)" >> $DMT_WORK/queue5.log; fi
