#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=24:00:00
#SBATCH --job-name=Si-heat-conduction
# Add the lines your cluster needs here (account, partition, module load ...).
# Si: heat conduction. Written by DFT Studio. Runs the whole job without Studio.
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
finished() {
  if ! grep -q "JOB DONE" "$1" || grep -q "convergence NOT achieved" "$1"; then echo "$1: not finished" >&2; exit 1; fi
}
trap 'code=$?; pack || true; date +%s >> .times; echo $code > .finished' EXIT
rm -f .finished
date +%s > .times
NP=${SLURM_NTASKS:-3}
MPIRUN=${MPIRUN:-mpirun}

echo "GPAW"
$MPIRUN -n $NP gpaw python calc.py
echo "Collisions of the vibrations"
gpaw python heat_flow.py 4.6 60 $NP > heat_flow.out
