#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --time=24:00:00
#SBATCH --job-name=MoS2-curvature-spin-and-Hall-e
# Add the lines your cluster needs here (account, partition, module load ...).
# MoS2: curvature, spin and Hall effects. Written by DFT Studio. Runs the whole job without Studio.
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
NP=${SLURM_NTASKS:-3}
MPIRUN=${MPIRUN:-mpirun}

echo "Self-consistent ground state"
$MPIRUN -n $NP pw.x -in scf.in > scf.out
echo "Bloch states on the full grid"
$MPIRUN -n $NP pw.x -in nscf.in > nscf.out
echo "Choosing the energy window"
python3 prepare.py > prepare.out
echo "Neighbours of every k-point"
wannier90.x -pp wannier > neighbours.out
echo "Overlaps between k-points"
$MPIRUN -n $NP pw2wannier90.x -in overlaps.in > overlaps.out
echo "Choosing the states that take part"
python3 window.py > window.out
echo "Localising the orbitals"
wannier90.x wannier > wannier.out
echo "Symmetry of the orbitals"
python3 symmetry.py wannier90.x > symmetry.out
echo "Spin of the orbitals"
python3 spin.py > spin.out
echo "Bands along the path, for comparison"
$MPIRUN -n $NP pw.x -in bands.in > bands.out
