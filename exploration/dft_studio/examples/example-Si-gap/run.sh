#!/bin/bash
# Si ground state and gap (tb09). Written by DFT Studio. Runs the whole job without Studio.
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=24:00:00
#SBATCH --job-name=Si-ground-state-and-gap-tb09-
# Add the lines your cluster needs here (account, partition, module load ...).
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
NP=${SLURM_NTASKS:-1}
MPIRUN=${MPIRUN:-mpirun}

echo "GPAW"
$MPIRUN -n $NP gpaw python calc.py
