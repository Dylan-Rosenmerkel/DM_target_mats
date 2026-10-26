#!/bin/bash
# QCDark2 timing probe for SrCd2Sb2 (Q4), after the GaAs autorelax rerun; bash builtin time (/usr/bin/time is not installed).
until grep -q "Q3b autorelax GaAs rerun end" $HOME/work/queue3.log; do sleep 120; done
R=/home/user/DM_target_mats; mkdir -p $HOME/work/qcdark2_srcd2sb2; cd $HOME/work/qcdark2_srcd2sb2
echo "$(date -u +%m-%d_%H:%M) Q4 QCDark2 probe start (retry)" >> $HOME/work/queue3.log
export OMP_NUM_THREADS=4
{ time timeout 14400 python -m qcdark2.dielectric_pyscf $R/specs/qcdark2/SrCd2Sb2_probe.in ; } > probe.log 2>&1; rc=$?
echo "rc $rc" > probe_done
echo "$(date -u +%m-%d_%H:%M) Q4 QCDark2 probe end rc $rc $(grep real probe.log | tail -1)" >> $HOME/work/queue3.log
