#!/bin/bash
# Fresh-session chain: Wannier 4^3 (quick validation) -> Wannier 6^3 (production) -> remaining direct-DFT stages.
set -e
REPO=$(cd "$(dirname "$0")/../.." && pwd); export REPO
export QE_BIN=${QE_BIN:-$HOME/opt/qe/bin} W90_BIN=${W90_BIN:-$HOME/opt/wannier90}
WORK=${WORK:-${DMT_WORK:-$HOME/work}/SrSn2As2}; mkdir -p "$WORK"
cp "$REPO"/dft/SrSn2As2/{qeio.py,kpaths.py,pipeline.py,dielectric.py,sensitivity.py,relaxed.json,wannier_run.py} "$WORK"/
cp -r "$REPO"/dft/SrSn2As2/pseudo "$WORK"/
cd "$WORK"
nohup bash -c "python3 wannier_run.py 4 > wannier_k4.log 2>&1; python3 wannier_run.py 6 nscf w90 analyse > wannier_k6.log 2>&1; \
  python3 pipeline.py bands_soc > pipeline.log 2>&1; python3 sensitivity.py > sensitivity.log 2>&1; \
  python3 pipeline.py scf_nosoc bands_nosoc >> pipeline.log 2>&1" > /dev/null 2>&1 &
echo "started in $WORK"
