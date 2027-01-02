#!/bin/bash
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
# Queue 58 (2026-11-30): "new computer" test of the install scripts (INSTALL.md). After queue 57 (Yambo K8 + smoke test in this
# checkout): clone the repository into an empty directory and install it there from nothing with EMPTY DMT_OPT / DMT_WORK
# (new .venv, new micromamba, new ROOT env, new CCDarkSens export + patches + build), then run the smoke tests in the clone.
# Queue 51 (GPAW F6/F8, memory) is paused while this runs. The test tree is deleted afterwards (keeps its logs).
R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue58.log; }
until tail -n1 $DMT_WORK/queue57.log 2>/dev/null | grep -q "queue 57 finished"; do sleep 120; done
grep -q "^51 " scripts/queue/paused.txt || echo "51 # paused by queue 58 (fresh-install test, memory)" >> scripts/queue/paused.txt
pkill -f run_queue51.sh; pkill -f gw_run.py; sleep 5
T=$DMT_WORK/fresh_install; L=$DMT_WORK/fresh_install_logs; mkdir -p $L
if [ ! -f $L/PASSED ]; then
  rm -rf $T; mkdir -p $T
  log "fresh clone + install start"
  git clone -q --no-local "$R" $T/DM_target_mats && git -C $T/DM_target_mats fetch -q "$R" refs/remotes/origin/ccdarksens:refs/remotes/origin/ccdarksens
  ( cd $T/DM_target_mats && env -i HOME="$HOME" PATH=/usr/local/bin:/usr/bin:/bin TERM=dumb DMT_WORK=$T/work DMT_OPT=$T/opt DMT_JOBS=2 \
      bash -c 'bash scripts/install.sh python ccdarksens && . scripts/env.sh && python scripts/check_install.py && bash scripts/smoke_test.sh core pcc ccdarksens' ) \
      > $L/install_and_smoke.log 2>&1 && touch $L/PASSED
  cp $T/work/smoke/*.log $T/work/smoke/*.json $L/ 2>/dev/null; cp $T/work/ccd_build/src/build/*.log $L/ 2>/dev/null
  log "fresh install test: $( [ -f $L/PASSED ] && echo PASSED || echo FAILED ) ($(tail -n1 $L/install_and_smoke.log))"
  rm -rf $T
fi
sed -i '/^51 /d' scripts/queue/paused.txt; log "queue 51 unpaused"; bash scripts/queue/resume_all.sh >/dev/null
log "queue 58 finished"
