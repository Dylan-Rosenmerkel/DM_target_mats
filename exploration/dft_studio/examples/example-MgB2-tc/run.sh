#!/bin/bash
# MgB2: tc. Written by DFT Studio. Runs the whole job without Studio.
# At the end it packs the outputs into results.tgz: open that file on the Runs page to see the results there.
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=24:00:00
#SBATCH --job-name=MgB2-tc
# Add the lines your cluster needs here (account, partition, module load ...).
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1
pack() {
  find . -type f -size -50M ! -path './pseudo/*' ! -name 'results.*' ! -name '.results*' ! -name '*.gpw' ! -name '*wfc*' \
    ! -name '*.mix*' ! -name 'charge-density*' ! -name '*.upf' ! -name '*.UPF' ! -name 'UNK*' -print0 > .results.list
  [ -f results.json ] && printf "./results.json\0" >> .results.list
  tar czf .results.part --null -T .results.list && mv .results.part results.tgz
  rm -f .results.list
  echo "Outputs packed into $PWD/results.tgz"
}
trap 'pack || true' EXIT
NP=${SLURM_NTASKS:-2}
MPIRUN=${MPIRUN:-mpirun}

echo "Dense grid for the Fermi surface"
$MPIRUN -n $NP pw.x -in fermi.in > fermi.out
echo "Self-consistent ground state"
$MPIRUN -n $NP pw.x -in scf.in > scf.out
echo "Vibrations and their coupling to the electrons"
$MPIRUN -n $NP ph.x -in ph.in > ph.out
echo "Force constants between atoms"
q2r.x -in q2r.in > q2r.out
echo "Eliashberg function"
matdyn.x -in matdyn.in > matdyn.out
