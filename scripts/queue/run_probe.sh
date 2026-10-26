#!/bin/bash
# QCDark2 timing probe for SrCd2Sb2 (Q4) via src/analysis/run_qcdark2.py (ECP workaround); bash builtin time.
R=/home/user/DM_target_mats; mkdir -p $HOME/work/qcdark2_srcd2sb2; cd $HOME/work/qcdark2_srcd2sb2
export OMP_NUM_THREADS=4
echo "$(date -u +%m-%d_%H:%M) Q4 QCDark2 probe start (wrapper)" >> $HOME/work/queue3.log
{ time timeout 14400 python $R/src/analysis/run_qcdark2.py $R/specs/qcdark2/SrCd2Sb2_probe.in ; } > probe.log 2>&1; rc=$?
echo "rc $rc" > probe_done
echo "$(date -u +%m-%d_%H:%M) Q4 QCDark2 probe end rc $rc $(grep real probe.log | tail -1)" >> $HOME/work/queue3.log
