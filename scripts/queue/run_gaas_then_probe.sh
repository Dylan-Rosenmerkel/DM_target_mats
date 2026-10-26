#!/bin/bash
# GaAs autorelax (rattle test with gentle SCF; earlier steps are cached), then the QCDark2 SrCd2Sb2 timing probe.
export OMP_NUM_THREADS=1 GPAW_SETUP_PATH=$HOME/opt/gpaw-setups:/usr/local/lib/python3.13/dist-packages/gpaw_data/setups
L=$HOME/work/queue3.log; R=/home/user/DM_target_mats
echo "$(date -u +%m-%d_%H:%M) Q3c autorelax GaAs (rattle fix) start" >> $L
(cd $R/src && python -m dmchain run ../specs/autorelax/GaAs.yaml --only structure,relax > $HOME/work/autorelax_GaAs.log 2>&1); rc=$?
echo "$(date -u +%m-%d_%H:%M) Q3c autorelax GaAs end $rc" >> $L
mkdir -p $HOME/work/qcdark2_srcd2sb2; cd $HOME/work/qcdark2_srcd2sb2; export OMP_NUM_THREADS=4
echo "$(date -u +%m-%d_%H:%M) Q4 QCDark2 probe start (retry)" >> $L
{ time timeout 14400 python -m qcdark2.dielectric_pyscf $R/specs/qcdark2/SrCd2Sb2_probe.in ; } > probe.log 2>&1; rc=$?
echo "rc $rc" > probe_done
echo "$(date -u +%m-%d_%H:%M) Q4 QCDark2 probe end rc $rc $(grep real probe.log | tail -1)" >> $L
