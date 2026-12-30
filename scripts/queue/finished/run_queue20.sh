#!/bin/bash
# Queue 20 (2026-11-25, user: "start that next large job"): G0W0@PBE + SOC for the SrSn2As2 Gamma gap (dft/SrSn2As2/gw_run.py).
# Stages, cheapest first, so a usable answer exists early and the later ones measure convergence:
#   A  K=4, ECUT_GW=100 eV, plasmon-pole       (first answer)
#   B  K=6, ECUT_GW=150 eV extrapolated, PPA   (k and cutoff convergence)
#   C  K=6, ECUT_GW=150 eV extrapolated, full-frequency integration (final number)
# Survives resets (every ~5 h): every step skips work whose output exists; G0W0 caches each q-point; ~/work/gw is mirrored into
# dft/SrSn2As2/runs/gw/ every 15 min (results, q-point caches, logs; not the .gpw files) and restored from there if ~/work was wiped.
# Relaunched by scripts/queue/resume_all.sh. Log: ~/work/queue20.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; W=$DMT_WORK/gw; M=$R/dft/SrSn2As2/runs/gw
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue20.log; }
mkdir -p $W $M && cd $W
sync_out(){ cp -u $W/gw_*.json $W/exx_kconv*.json $W/gs_*.txt $W/g0w0_*.txt $M/ 2>/dev/null; for d in $W/qcache_*; do [ -d "$d" ] && mkdir -p $M/$(basename $d) && cp -u $d/* $M/$(basename $d)/ 2>/dev/null; done; true; }
restore(){ for d in $M/qcache_*; do [ -d "$d" ] && mkdir -p $W/$(basename $d) && cp -n $d/* $W/$(basename $d)/ 2>/dev/null; done; cp -n $M/gw_*.json $M/exx_kconv*.json $W/ 2>/dev/null; true; }
restore
( while sleep 900; do sync_out; done ) & SYNC=$!
trap 'kill $SYNC 2>/dev/null' EXIT
stage(){  # name K ECUT_GW EXTRAP PPA
  local tag=$1; shift
  local out=$W/gw_k$1_e$2$([ "$3" = 1 ] && echo x)_$([ "$4" = 1 ] && echo ppa || echo ff).json
  if [ -f "$out" ] && grep -q '"soc"' "$out"; then return; fi
  log "GW stage $tag start (K=$1 ECUT_GW=$2 EXTRAP=$3 PPA=$4)"
  K=$1 ECUT_GW=$2 EXTRAP=$3 PPA=$4 GPAW_PAR='{"domain": 1, "band": 1}' \
    mpiexec --allow-run-as-root -n ${NP:-4} gpaw python $R/dft/SrSn2As2/gw_run.py >> $W/gw_$tag.log 2>&1 \
    && log "GW stage $tag done: $(grep -h 'Gamma gap' $W/gw_$tag.log | tail -2 | tr '\n' ' ')" || log "GW stage $tag FAILED (see $W/gw_$tag.log)"
  sync_out
}
stage A 4 100 0 1
# 2026-11-28: B and C were OOM-killed (signal 9) at the start of G0W0 while queues 22 and 25 held ~6 GB; wait for 25 (queue 22 itself waits for 20: no deadlock)
for q in 25; do until tail -n1 $DMT_WORK/queue$q.log 2>/dev/null | grep -q "queue $q finished"; do sleep 300; done; done
stage B 6 150 1 1
# 2026-11-28 17:48: B finished all 32 q-points, then was OOM-killed (RSS grew to ~3.5 GB/rank over the q loop); a rerun
# reads every q-point from the cache, so only the final assembly + SOC step is left. C (K6/150 full frequency) needs BLACS for
# the block distribution and is too big undistributed: replaced by C4 = full frequency at stage-A settings, compared with A
# to measure the plasmon-pole error.
# 2026-11-28 18:25: C4 OOM-killed on 4 ranks (808 frequencies, chi0_wGG 1.13 GB/rank, RSS 3.6 GB/rank); undistributed memory is per
# rank, so run it on 2 ranks. First the cheap exchange k-convergence check (exx_kconv.py, K = 4 6 8 10), which tests the stage-B verdict.
# 2026-11-28 18:46: the 500 eV / 40-band run did K=4, 6 (d = +0.797, +0.328 eV: reproduces the stage A/B values) and was OOM-killed
# at K=8 (5.9 GB/rank). Lighter settings: 400 eV, 30 bands, K = 4 6 8 (K=10 only if K=8 fits easily: run separately).
if false; then   # 2026-11-28: K=8 moved to queue 50 (runs alone); rerunning it here OOMs next to C4 / ZrTe5
  log "EXX k-convergence (400 eV, 30 bands) start"
  KS="4 6 8" ECUT_GS=400 NB=30 mpiexec --allow-run-as-root -n 2 gpaw python $R/dft/SrSn2As2/exx_kconv.py >> $W/exx_kconv2.log 2>&1 \
    && log "EXX k-convergence done: $(grep -h 'd(exx' $W/exx_kconv2.log | tr '\n' ' ')" || log "EXX k-convergence FAILED (see $W/exx_kconv2.log)"
  cp -u $W/exx_kconv*.json $M/ 2>/dev/null
fi
# C4 was OOM-killed on 2 ranks too (6.4 GB/rank: the undistributed chi0 copies scale with ranks); 1 rank, ~7 GB, slow
NP=1 stage C4 4 100 0 0
sync_out
log "queue 20 finished"
