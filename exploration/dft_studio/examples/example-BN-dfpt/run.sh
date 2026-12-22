#!/bin/bash
# BN dfpt. Written by DFT Studio. Runs the whole job without Studio.
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=24:00:00
#SBATCH --job-name=BN-dfpt
# Add the lines your cluster needs here (account, partition, module load ...).
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
NP=${SLURM_NTASKS:-1}
MPIRUN=${MPIRUN:-mpirun}

echo "Self-consistent ground state"
$MPIRUN -n $NP pw.x -in scf.in > scf.out
echo "Response to atomic displacements and electric fields"
$MPIRUN -n $NP ph.x -in ph.in > ph.out
echo "Separating the electric part"
python3 strip.py > strip.out
echo "Force constants between atoms"
q2r.x -in q2r.in > q2r.out
