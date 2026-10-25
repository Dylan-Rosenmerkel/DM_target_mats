#!/bin/bash
# Queue 3 (2026-10-25). Resumable: every job skips finished work (dmchain stage markers, autorelax JSON records, cached DOS files),
# so after a container restart just relaunch:  nohup bash scripts/queue/run_queue3.sh &   Log: ~/work/queue3.log
#   Q1 (1 core, now)      G4b semicore levels from TB09 DOS: Ge, GaAs, SrCd2Sb2           src/analysis/semicore_levels.py
#   Q2 (1 core, now)      Y3 charge-yield transferability: joint fit + leave-one-out      src/analysis/yield_universality.py
#   Q3 (4 cores, after ZPR) autorelax validation: Si, GaAs, SrSn2As2 (measured z), SrCd2Sb2   specs/autorelax/*.yaml
#   Q4 (4 cores)          G1b QCDark2 timing probe for SrCd2Sb2 (def2-SVP + ECP, k 2^3, no LFE)  specs/qcdark2/SrCd2Sb2_probe.in
R=/home/user/DM_target_mats; L=$HOME/work/queue3.log
export OMP_NUM_THREADS=1
log() { echo "$(date -u +%m-%d_%H:%M) $*" >> $L; }
cd $R
log "queue3 start"
( [ -f data/benchmarks/semicore_levels.json ] && python -c "import json,sys; d=json.load(open('data/benchmarks/semicore_levels.json')); sys.exit(0 if 'SrCd2Sb2' in d else 1)" ) \
  || pgrep -f "^python src/analysis/semicore_levels.py" >/dev/null \
  || { log "Q1 semicore start"; GPAW_SETUP_PATH=/usr/local/lib/python3.13/dist-packages/gpaw_data/setups python src/analysis/semicore_levels.py >> $HOME/work/semicore.log 2>&1 & }
[ -f data/benchmarks/yield_universality.json ] || pgrep -f "^python src/analysis/yield_universality.py" >/dev/null \
  || { log "Q2 yield universality start"; GPAW_SETUP_PATH=/usr/local/lib/python3.13/dist-packages/gpaw_data/setups nohup python src/analysis/yield_universality.py > $HOME/work/yield_univ.log 2>&1 & }
while pgrep -f "gpaw python .*zpr_run.py" >/dev/null; do sleep 300; done
log "ZPR finished or not running"
export GPAW_SETUP_PATH=$HOME/opt/gpaw-setups:/usr/local/lib/python3.13/dist-packages/gpaw_data/setups
for m in Si GaAs SrSn2As2 SrCd2Sb2; do
  log "Q3 autorelax $m start"
  (cd src && python -m dmchain run ../specs/autorelax/$m.yaml --only structure,relax > $HOME/work/autorelax_$m.log 2>&1)
  log "Q3 autorelax $m end $?"
done
if [ ! -f $HOME/work/qcdark2_srcd2sb2/probe_done ]; then
  mkdir -p $HOME/work/qcdark2_srcd2sb2; log "Q4 QCDark2 probe start"
  ( cd $HOME/work/qcdark2_srcd2sb2 && /usr/bin/time -v timeout 14400 python -m qcdark2.dielectric_pyscf $R/specs/qcdark2/SrCd2Sb2_probe.in > probe.log 2>&1; echo "rc $?" > probe_done )
  log "Q4 QCDark2 probe end $(cat $HOME/work/qcdark2_srcd2sb2/probe_done)"
fi
log "QUEUE3DONE"
