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
echo "export QE_BIN=$BUILD/qe/bin   # libxc build: $BUILD/qe_xc/bin"
echo "QE ready: $BUILD/qe/bin/pw.x ; pseudopotentials are already in dft/SrSn2As2/pseudo/"
