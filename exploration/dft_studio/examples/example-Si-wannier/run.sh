#!/bin/bash
# Si wannier. Written by DFT Studio. Runs the whole job without Studio.
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=24:00:00
#SBATCH --job-name=Si-wannier
# Add the lines your cluster needs here (account, partition, module load ...).
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
NP=${SLURM_NTASKS:-1}
MPIRUN=${MPIRUN:-mpirun}

echo "GPAW"
$MPIRUN -n $NP gpaw python calc.py
echo "Neighbours of every k-point"
wannier90.x -pp wannier > neighbours.out
echo "Overlaps between k-points"
gpaw python overlaps.py > overlaps.out
echo "Localising the orbitals"
wannier90.x wannier > wannier.out
