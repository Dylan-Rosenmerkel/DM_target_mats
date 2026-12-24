#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=24:00:00
#SBATCH --job-name=PbTe-density-of-states-without
# Add the lines your cluster needs here (account, partition, module load ...).
# PbTe: density of states without spin-orbit coupling. Written by DFT Studio. Runs the whole job without Studio.
# At the end it packs the outputs into results.tgz: open that file on the Runs page to see the results there.
set -e
# a queue runs a copy of this script from somewhere else, but tells where it was submitted
cd "${SLURM_SUBMIT_DIR:-${PBS_O_WORKDIR:-$(dirname "$0")}}"
export OMP_NUM_THREADS=1
pack() {
  find . -type f -size -50M ! -path './pseudo/*' ! -name 'results.*' ! -name '.results*' ! -name '*.gpw' ! -name '*wfc*' \
    ! -name '*.mix*' ! -name 'charge-density*' ! -name '*.upf' ! -name '*.UPF' ! -name 'UNK*' -print0 > .results.list
  [ -f results.json ] && printf "./results.json\0" >> .results.list
  tar czf .results.part --null -T .results.list && mv .results.part results.tgz
  rm -f .results.list
  echo "Outputs packed into $PWD/results.tgz"
}
trap 'code=$?; pack || true; echo $code > .finished' EXIT
NP=${SLURM_NTASKS:-1}
MPIRUN=${MPIRUN:-mpirun}

echo "Self-consistent ground state"
$MPIRUN -n $NP pw.x -in scf.in > scf.out
echo "Dense k-points"
$MPIRUN -n $NP pw.x -in nscf.in > nscf.out
echo "Projecting the states onto atoms"
$MPIRUN -n $NP projwfc.x -in proj.in > proj.out
