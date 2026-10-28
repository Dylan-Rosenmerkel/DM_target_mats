#!/bin/bash
# Si tetrahedron vs eta -> 0 at 3 q points (replaces the full tetrahedron response, > 2 h per q); last in queue 5
until grep -qE "scs_soc (done|FAILED)" ~/work/queue5.log 2>/dev/null && grep -qE "gaas_newmat3 (done|FAILED)" ~/work/queue5.log; do sleep 60; done
cd /home/user/DM_target_mats/src/analysis; export OMP_NUM_THREADS=1
if mpiexec --allow-run-as-root -n 4 gpaw python tetra_check.py > ~/work/queue5_tetra_check.log 2>&1; then echo "[$(date -u +%T)] tetra_check done" >> ~/work/queue5.log
else echo "[$(date -u +%T)] tetra_check FAILED (see ~/work/queue5_tetra_check.log)" >> ~/work/queue5.log; fi
