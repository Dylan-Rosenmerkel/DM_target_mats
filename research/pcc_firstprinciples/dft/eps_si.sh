#!/bin/bash
# PBE electronic dielectric constant of bulk Si (DFPT, ph.x epsil, no local fields beyond RPA+xc as ph.x does), at the PBE
# lattice constant 5.469 A, 40 Ry, PseudoDojo NC SR PBE; 10x10x10 shifted k. The charged-defect corrections must use the
# dielectric constant of the same functional as the total energies (Freysoldt, Neugebauer & Van de Walle, PRL 102, 016402
# (2009)); experiment is 11.7, PBE overestimates it slightly. Usage: eps_si.sh <workdir> [np]. Output: <workdir>/eps.json
set -e
W=$1; NP=${2:-4}
mkdir -p $W && cd $W
PS=${PCCFP_PSEUDO:-${IFX_PSEUDO:-$HOME/work/interfaces/pseudo}}
CA=$(python3 -c "print(5.469/0.529177210903)")
MPI=${DMT_MPIRUN:-mpirun --allow-run-as-root}
cat > scf.in <<EOI
&control
  calculation='scf', prefix='si', outdir='./tmp', pseudo_dir='$PS'
/
&system
  ibrav=2, celldm(1)=$CA, nat=2, ntyp=1, ecutwfc=40
/
&electrons
  conv_thr=1d-12
/
ATOMIC_SPECIES
Si 28.0855 Si.upf
ATOMIC_POSITIONS crystal
Si 0.00 0.00 0.00
Si 0.25 0.25 0.25
K_POINTS automatic
10 10 10 1 1 1
EOI
cat > ph.in <<EOI
eps
&inputph
  prefix='si', outdir='./tmp', tr2_ph=1d-16, epsil=.true., trans=.false., fildyn='si.dyn'
/
0.0 0.0 0.0
EOI
$MPI -np $NP $QE_BIN/pw.x -in scf.in > scf.out 2>&1
$MPI -np $NP $QE_BIN/ph.x -in ph.in > ph.out 2>&1
python3 - <<'EOP'
import json, re
t = open('ph.out').read()
blk = t.split('Dielectric constant in cartesian axis')[1].splitlines()[2:5]
eps = [[float(v) for v in re.findall(r'-?\d+\.\d+', l)] for l in blk]
e = (eps[0][0] + eps[1][1] + eps[2][2]) / 3
json.dump(dict(eps_inf=e, tensor=eps, method='DFPT PBE 40 Ry 10^3 k, a=5.469'), open('eps.json', 'w'), indent=1)
print('eps_inf = %.3f' % e)
EOP
rm -rf tmp _ph0
