#!/bin/bash
until grep -q "Q3 autorelax SrCd2Sb2 end" $HOME/work/queue3.log; do sleep 120; done
echo "$(date -u +%m-%d_%H:%M) Q3b autorelax GaAs rerun start" >> $HOME/work/queue3.log
export OMP_NUM_THREADS=1 GPAW_SETUP_PATH=$HOME/opt/gpaw-setups:/usr/local/lib/python3.13/dist-packages/gpaw_data/setups
cd /home/user/DM_target_mats/src && python -m dmchain run ../specs/autorelax/GaAs.yaml --only structure,relax > $HOME/work/autorelax_GaAs.log 2>&1
echo "$(date -u +%m-%d_%H:%M) Q3b autorelax GaAs rerun end $?" >> $HOME/work/queue3.log
