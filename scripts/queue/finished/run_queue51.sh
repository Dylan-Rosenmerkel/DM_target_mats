#!/bin/bash
# Queue 51 (2026-11-29, user: "do both of these and compare" = GPAW with ScaLAPACK + QE/Yambo): GPAW G0W0 beyond K6 for the SrSn2As2
# Gamma ordering. Uses the ScaLAPACK build in ~/opt/gpaw_sl (PYTHONPATH) and reads exx/vxc at Gamma from exx_kconv*.json (EXX_JSON; the
# in-code EXX step needs ~14 GB at K6/711 bands; validated: K4 with EXX_JSON reproduces stage A to 0.1 meV). 100 eV, no extrapolation
# (stage B: the deciding differential is the same at all three extrapolation cutoffs).
#   K6/100 PPA (cutoff check vs stage B) -> K8/100 PPA -> K6/100 FF (block-distributed, needs BLACS) -> K8/100 FF
# Steps skip finished work and G0W0 caches every q-point. Log: ~/work/queue51.log; mirror: dft/SrSn2As2/runs/gw/
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; W=$DMT_WORK/gw; M=$R/dft/SrSn2As2/runs/gw
export PYTHONPATH=$DMT_OPT/gpaw_sl/site${PYTHONPATH:+:$PYTHONPATH}
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue51.log; }
mkdir -p $W $M && cd $W
for d in $M/qcache_*; do [ -d "$d" ] && mkdir -p $W/$(basename $d) && cp -n $d/* $W/$(basename $d)/ 2>/dev/null; done; cp -n $M/gw_*.json $M/exx_kconv*.json $W/ 2>/dev/null
sync_out(){ cp -u $W/gw_*.json $W/g0w0_*.txt $M/ 2>/dev/null; for d in $W/qcache_*; do [ -d "$d" ] && mkdir -p $M/$(basename $d) && cp -u $d/* $M/$(basename $d)/ 2>/dev/null; done; true; }
( while sleep 900; do sync_out; done ) & SYNC=$!
trap 'kill $SYNC 2>/dev/null' EXIT
python -c "import gpaw.cgpaw as c; assert hasattr(c, 'new_blacs_context')" || { log "GPAW ScaLAPACK build missing ($DMT_OPT/gpaw_sl): rebuild, see HANDOFF"; log "queue 51 finished"; exit; }
stage(){  # tag K PPA NBLOCKS EXX_JSON
  local out=$W/gw_k$2_e100_$([ "$3" = 1 ] && echo ppa || echo ff).json
  if [ -f "$out" ] && grep -q '"soc"' "$out"; then return; fi
  log "GPAW-SL stage $1 start (K=$2 PPA=$3)"
  K=$2 ECUT_GW=100 EXTRAP=0 PPA=$3 NBLOCKS=$4 EXX_JSON=$W/$5 GPAW_PAR='{"domain": 1, "band": 1}' \
    mpiexec --allow-run-as-root -n 4 gpaw python $R/dft/SrSn2As2/gw_run.py >> $W/gw_$1.log 2>&1 \
    && log "GPAW-SL stage $1 done: $(grep -h 'Gamma gap' $W/gw_$1.log | tail -2 | tr '\n' ' ')" || log "GPAW-SL stage $1 FAILED (see $W/gw_$1.log)"
  sync_out
}
stage P6 6 1 0 exx_kconv.json
stage P8 8 1 0 exx_kconv_e300_nb28.json
stage F6 6 0 1 exx_kconv.json
stage F8 8 0 1 exx_kconv_e300_nb28.json
sync_out
log "queue 51 finished"
