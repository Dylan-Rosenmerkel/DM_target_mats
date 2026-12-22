#!/bin/bash
# Relaunch the ACTIVE queues after a container restart or reset (processes die; ~/work may or may not survive). Idempotent and locked:
# a queue already running or finished is left alone, every step inside a queue skips work whose output exists, and long steps
# checkpoint (GW: per q-point cache). Called by the SessionStart hook (.claude/settings.json), by the hourly scheduled check-in, and
# by hand. Queues 9-19 are finished and retired (old launcher: resume_all_q9-19.sh); do not add them back, they would redo old work
# if ~/work was wiped.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
cd $DMT_REPO || exit 0
mkdir -p $DMT_WORK
exec 9>$DMT_WORK/.resume_all.flock
flock -n 9 || { echo "resume_all already running"; exit 0; }
up(){ pgrep -f "^(/usr)?/bin/(ba)?sh (.*/)?scripts/queue/$1( |$)" >/dev/null; }  # anchored: a command line that merely mentions the script must not count
fin(){ tail -n1 $DMT_WORK/queue$1.log 2>/dev/null | grep -q "queue $1 finished"; }
for q in 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45 46 47 48 49 50 51 52 53 54 55 56 57 58 59 60 61 62 63 64 65 66 67 68 69 70 71 72 73 74 75 76 77 78 79 80 81 82 83 84 85 86 87 88 89 92 93 94 90 91; do
  s=scripts/queue/run_queue$q.sh
  [ -x "$s" ] || continue
  if grep -qE "^$q( |$)" scripts/queue/paused.txt 2>/dev/null; then continue; fi        # paused by the user
  if ! fin $q && ! up run_queue$q.sh; then
    echo "[$(date -u +%F' '%T)] (re)launch by resume_all" >> $DMT_WORK/queue$q.log
    setsid nohup "$s" >/dev/null 2>&1 < /dev/null 9>&- &
    echo "queue$q launched"
  fi
done
