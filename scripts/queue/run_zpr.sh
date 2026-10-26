#!/bin/bash
export GPAW_SETUP_PATH=$HOME/opt/gpaw-setups OMP_NUM_THREADS=1
R=/home/user/DM_target_mats; mkdir -p $HOME/work/zpr && cd $HOME/work/zpr
mpiexec --allow-run-as-root -n 3 gpaw python $R/dft/SrSn2As2/zpr_run.py >> zpr.log 2>&1; echo "ZPRDONE $?" >> zpr.log
