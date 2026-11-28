#!/bin/bash
# Recreate the computational environment from scratch (Ubuntu 24.04, ~25 min).
# Usage: bash scripts/setup_env.sh [/path/to/build/dir]
set -e
BUILD=${1:-$HOME/opt}; mkdir -p "$BUILD"
export DEBIAN_FRONTEND=noninteractive
apt-get update -qq
apt-get install -y -qq gfortran make openmpi-bin libopenmpi-dev libfftw3-dev libopenblas-dev liblapack-dev \
    texlive-latex-recommended texlive-latex-extra texlive-science texlive-fonts-recommended latexmk
pip install -q numpy scipy matplotlib pytest ase spglib seekpath jupyter nbformat nbconvert ipykernel
# Quantum ESPRESSO 7.3.1 (the Ubuntu quantum-espresso 6.7 package crashes reading UPF v2 -> do NOT use it)
if [ ! -x "$BUILD/qe/bin/pw.x" ]; then
  git clone -q --depth 1 --branch qe-7.3.1 https://github.com/QEF/q-e.git "$BUILD/qe"
  (cd "$BUILD/qe" && ./configure MPIF90=mpif90 --with-scalapack=no > configure.log 2>&1 && make -j"$(nproc)" pw ph pp > make.log 2>&1)
fi
# second build with libxc (r2SCAN, mBJ/TB09 meta-GGAs)
apt-get install -y -qq libxc-dev
if [ ! -x "$BUILD/qe_xc/bin/pw.x" ]; then
  git clone -q --depth 1 --branch qe-7.3.1 https://github.com/QEF/q-e.git "$BUILD/qe_xc"
  (cd "$BUILD/qe_xc" && ./configure MPIF90=mpif90 --with-scalapack=no --with-libxc --with-libxc-prefix=/usr/lib/x86_64-linux-gnu --with-libxc-include=/usr/include > configure.log 2>&1 \
     && sed -i 's#-L/usr/lib/x86_64-linux-gnu/lib #-L/usr/lib/x86_64-linux-gnu #' make.inc && make -j"$(nproc)" pw > make.log 2>&1)
fi
# Wannier90 3.1.0 (pw2wannier90.x is part of the QE "pp" target above)
if [ ! -x "$BUILD/wannier90/wannier90.x" ]; then
  git clone -q --depth 1 --branch v3.1.0 https://github.com/wannier-developers/wannier90.git "$BUILD/wannier90"
  (cd "$BUILD/wannier90" && cp config/make.inc.gfort make.inc && make -j"$(nproc)" wannier post > make.log 2>&1)
fi
# GPAW (r2SCAN + spin-orbit, which QE cannot do). Setups are generated locally (wiki.fysik.dtu.dk is blocked).
pip install -q gpaw phonopy pyscf pdfplumber dftd4   # dftd4: r2SCAN-D4 relaxes (autorelax); pyscf: large-q tail (dmtargets.large_q); pdfplumber: si_yield_data.py
if [ ! -f "$BUILD/gpaw-setups/Cd.PBE" ]; then
  mkdir -p "$BUILD/gpaw-setups" && (cd "$BUILD/gpaw-setups" && for el in Sr Sn As In Sb Pb Te Bi Se Cd Si; do [ -f $el.PBE ] || gpaw-setup $el -f PBE > gen_$el.log 2>&1; done; for el in Ga Ge; do [ -f $el.PBE ] || gpaw-setup $el -f PBE -c '[Ar]' > gen_${el}_3d.log 2>&1; done)
fi
# PBEsol setups (structure relaxations, dft/SrCd2Sb2/relax_variants.py)
(cd "$BUILD/gpaw-setups" && for el in Sr Sn As Cd Sb; do [ -f $el.PBEsol ] || gpaw-setup $el -f PBEsol > gen_${el}_pbesol.log 2>&1; done)
# TB09 always loads LDA setups (gpaw/xc/tb09.py); the stock LDA setups freeze Ga/Ge/As/Se 3d and Te 4d. Semicore LDA set for plan E6:
if [ ! -f "$BUILD/gpaw-setups-lda-sc/Te.LDA" ]; then
  mkdir -p "$BUILD/gpaw-setups-lda-sc" && (cd "$BUILD/gpaw-setups-lda-sc" && for el in Ga Ge As Se; do gpaw-setup $el -f LDA -c '[Ar]' > gen_$el.log 2>&1; done; gpaw-setup Te -f LDA -c '[Kr]' > gen_Te.log 2>&1)
fi
echo "export GPAW_SETUP_PATH=$BUILD/gpaw-setups   # run: mpiexec -n N gpaw python script.py"
date -u > "$BUILD/SETUP_DONE"   # marker: lets a new session see that this script completed
echo "export QE_BIN=$BUILD/qe/bin   # libxc build: $BUILD/qe_xc/bin"
echo "Wannier90: $BUILD/wannier90/wannier90.x"
echo "QE ready: $BUILD/qe/bin/pw.x ; pseudopotentials are already in dft/SrSn2As2/pseudo/"
