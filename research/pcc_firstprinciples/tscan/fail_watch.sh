#!/bin/bash
# Exits (waking the session) on the first sign of trouble in the overnight T-scan jobs, or when the pipeline is done.
L=~/work/dmt_fppcc/logs; DONE=$1; t0=$(date +%s)
while true; do
  for f in $L/auger_ctn?.log $L/coulomb_fine.log; do
    if grep -qE "Traceback|Error|Killed" "$f" 2>/dev/null; then echo "ERROR in $f"; grep -E -B3 -A6 "Traceback|Error|Killed" "$f" | tail -20; exit 1; fi
  done
  if grep -qE "fppcc_auger_ctn[0-9]: (FAIL|ERROR|KILL)" ~/work/queue/runner.log; then echo "queue failure"; grep -E "fppcc_auger_ctn" ~/work/queue/runner.log | tail -5; exit 1; fi
  for i in 0 1 2 3; do
    if grep -qE "fppcc_auger_ctn$i: DONE" ~/work/queue/runner.log; then :; fi
  done
  [ -f "$DONE" ] && grep -q PIPELINE_DONE "$DONE" && { echo "pipeline done"; exit 0; }
  [ -f "$DONE" ] && grep -q Traceback "$DONE" && { echo "pipeline error"; tail -20 "$DONE"; exit 1; }
  [ $(( $(date +%s) - t0 )) -gt 43200 ] && { echo "12 h timeout"; exit 0; }
  sleep 120
done
