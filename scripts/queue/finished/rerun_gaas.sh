#!/bin/bash
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
until grep -q "Q3 autorelax SrCd2Sb2 end" $DMT_WORK/queue3.log; do sleep 120; done
echo "$(date -u +%m-%d_%H:%M) Q3b autorelax GaAs rerun start" >> $DMT_WORK/queue3.log
export OMP_NUM_THREADS=1 GPAW_SETUP_PATH=$DMT_OPT/gpaw-setups:/usr/local/lib/python3.13/dist-packages/gpaw_data/setups
cd $DMT_REPO/src && python -m dmchain run ../specs/autorelax/GaAs.yaml --only structure,relax > $DMT_WORK/autorelax_GaAs.log 2>&1
echo "$(date -u +%m-%d_%H:%M) Q3b autorelax GaAs rerun end $?" >> $DMT_WORK/queue3.log
