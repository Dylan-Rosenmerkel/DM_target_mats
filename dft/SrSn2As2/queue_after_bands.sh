#!/bin/bash
# Wait for bands_soc to finish, pause the pipeline (skip no-SOC stages for now), run sensitivity tests, then resume no-SOC stages.
cd "$(dirname "$0")"
until grep -q "JOB DONE" bands_soc.out 2>/dev/null; do sleep 30; done
sleep 20
for p in $(pgrep -x python3); do grep -q "pipeline.py" /proc/$p/cmdline 2>/dev/null && kill $p; done
sleep 2; for p in $(pgrep -x pw.x) $(pgrep -x mpirun); do kill $p; done; sleep 5
echo "pipeline paused after bands_soc $(date -u)" >> pipeline.log
python3 sensitivity.py > sensitivity.log 2>&1
python3 pipeline.py scf_nosoc bands_nosoc >> pipeline.log 2>&1
