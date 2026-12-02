#!/bin/bash
# Resume the SrSn2As2 workflow in a fresh session (run from repo root after scripts/setup_env.sh).
# Work dir is outside git (large wavefunction files); finished outputs are copied back to dft/SrSn2As2/runs/.
set -e
REPO=$(cd "$(dirname "$0")/../.." && pwd)
export QE_BIN=${QE_BIN:-$HOME/opt/qe/bin}
WORK=${WORK:-${DMT_WORK:-$HOME/work}/SrSn2As2}; mkdir -p "$WORK"
cp "$REPO"/dft/SrSn2As2/{qeio.py,kpaths.py,pipeline.py,dielectric.py,sensitivity.py,relaxed.json} "$WORK"/
cp -r "$REPO"/dft/SrSn2As2/pseudo "$WORK"/
cd "$WORK"
# stages still to do (scf_soc and fine_soc are already in runs/; SCF must be redone because wavefunctions are not stored)
nohup bash -c "python3 pipeline.py scf_soc bands_soc > pipeline.log 2>&1; python3 sensitivity.py > sensitivity.log 2>&1; python3 pipeline.py scf_nosoc bands_nosoc >> pipeline.log 2>&1" > /dev/null 2>&1 &
echo "started in $WORK; copy finished *.out back with: cp \$WORK/*.out $REPO/dft/SrSn2As2/runs/"
