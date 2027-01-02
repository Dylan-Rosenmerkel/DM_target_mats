#!/bin/bash
# Relaunch queues 9-11 after a container restart (processes die, ~/work survives). Idempotent: a queue already running or finished is
# left alone; dmchain stages are hash-cached and autorelax resumes from its .traj/.json files. Run at every check-in.
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
cd $DMT_REPO
up(){ pgrep -f "^/bin/bash scripts/queue/$1" >/dev/null; }
done9(){ grep -q "queue 9 finished" $DMT_WORK/queue9.log 2>/dev/null; }
done10(){ grep -qE "srcd2as2 (done|FAILED)" $DMT_WORK/queue10.log 2>/dev/null; }
done11(){ grep -q "queue 11 finished" $DMT_WORK/queue11.log 2>/dev/null; }
if ! done9 && ! up run_queue9.sh; then echo "[$(date -u +%F' '%T)] resume after restart" >> $DMT_WORK/queue9.log; nohup scripts/queue/finished/run_queue9.sh >/dev/null 2>&1 & echo "queue9 relaunched"; fi
done9b(){ grep -q "queue 9b finished" $DMT_WORK/queue9.log 2>/dev/null; }
if done9 && ! done9b && ! up run_queue9b.sh; then nohup scripts/queue/finished/run_queue9b.sh >/dev/null 2>&1 & echo "queue9b relaunched"; fi
if ! done10 && ! up run_queue10.sh; then nohup scripts/queue/finished/run_queue10.sh >/dev/null 2>&1 & echo "queue10 relaunched (waits for 9)"; fi
if ! done11 && ! up run_queue11.sh; then nohup scripts/queue/finished/run_queue11.sh >/dev/null 2>&1 & echo "queue11 relaunched (waits for 10)"; fi
done12(){ grep -q "queue 12 finished" $DMT_WORK/queue12.log 2>/dev/null; }
if ! done12 && ! up run_queue12.sh; then nohup scripts/queue/finished/run_queue12.sh >/dev/null 2>&1 & echo "queue12 relaunched (waits for 11)"; fi
done13(){ grep -q "queue 13 finished" $DMT_WORK/queue13.log 2>/dev/null; }
if ! done13 && ! up run_queue13.sh; then nohup scripts/queue/finished/run_queue13.sh >/dev/null 2>&1 & echo "queue13 relaunched (waits for 12)"; fi
done14(){ grep -q "queue 14 finished" $DMT_WORK/queue14.log 2>/dev/null; }
if ! done14 && ! up run_queue14.sh; then nohup scripts/queue/finished/run_queue14.sh >/dev/null 2>&1 & echo "queue14 relaunched (waits for 13)"; fi
done15(){ grep -q "queue 15 finished" $DMT_WORK/queue15.log 2>/dev/null; }
if ! done15 && ! up run_queue15.sh; then nohup scripts/queue/finished/run_queue15.sh >/dev/null 2>&1 & echo "queue15 relaunched (waits for 14)"; fi
done16(){ grep -q "queue 16 finished" $DMT_WORK/queue16.log 2>/dev/null; }
if ! done16 && ! up run_queue16.sh; then nohup scripts/queue/finished/run_queue16.sh >/dev/null 2>&1 & echo "queue16 relaunched"; fi
done17(){ grep -q "queue 17 finished" $DMT_WORK/queue17.log 2>/dev/null; }
if ! done17 && ! up run_queue17.sh; then nohup scripts/queue/finished/run_queue17.sh >/dev/null 2>&1 & echo "queue17 relaunched"; fi
done18(){ grep -q "queue 18 finished" $DMT_WORK/queue18.log 2>/dev/null; }
if ! done18 && ! up run_queue18.sh; then nohup scripts/queue/finished/run_queue18.sh >/dev/null 2>&1 & echo "queue18 relaunched"; fi
done19(){ tail -n1 $DMT_WORK/queue19.log 2>/dev/null | grep -q "queue 19 finished"; }
if ! done19 && ! up run_queue19.sh; then nohup scripts/queue/finished/run_queue19.sh >/dev/null 2>&1 & echo "queue19 relaunched (waits for 18)"; fi
