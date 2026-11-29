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
# ---- 2026-11-29: GW cross-check tools (dft/SrSn2As2/yambo_gw.py, scripts/queue/run_queue51.sh, run_queue52.sh)
apt-get install -y -qq libscalapack-openmpi-dev libnetcdf-dev libnetcdff-dev libhdf5-openmpi-dev libxc-dev
# (a) GPAW with ScaLAPACK/BLACS in a separate directory (use with PYTHONPATH=$BUILD/gpaw_sl/site); needed for block-distributed
#     full-frequency G0W0. --no-cache-dir: otherwise pip reuses the cached stock wheel (no BLACS).
if [ ! -d "$BUILD/gpaw_sl/site/gpaw" ]; then
  mkdir -p "$BUILD/gpaw_sl" && cat > "$BUILD/gpaw_sl/siteconfig.py" <<'EOF'
mpi = True
compiler = 'mpicc'
libraries = ['xc', 'openblas', 'fftw3', 'scalapack-openmpi']
library_dirs = ['/usr/lib/x86_64-linux-gnu']
include_dirs = ['/usr/include']
scalapack = True
fftw = True
EOF
  GPAW_CONFIG="$BUILD/gpaw_sl/siteconfig.py" pip install -q --no-cache-dir --no-deps --no-binary gpaw --target "$BUILD/gpaw_sl/site" gpaw==26.7.0
fi
# (b) IOTK (Yambo's UPF reader needs it; Yambo's own download is a Git-LFS file the proxy will not serve): from the QE 6.6 archive
if [ ! -f "$BUILD/iotk/S3DE/iotk/src/libiotk.a" ]; then
  git clone -q --depth 1 --branch qe-6.6 --filter=blob:none --sparse https://github.com/QEF/q-e.git "$BUILD/qe66" && (cd "$BUILD/qe66" && git sparse-checkout set archive install)
  mkdir -p "$BUILD/iotk" && (cd "$BUILD/iotk" && tar xzf "$BUILD/qe66/archive/iotk-1.2.beta.tar.gz" && cp "$BUILD/qe66/install/iotk_config.h" S3DE/iotk/include/ \
    && cd S3DE/iotk/src && todo=$(ls *.f90 | grep -v -x -f <(grep -l -i '^ *program' *.f90)) \
    && for pass in $(seq 15); do left=""; for f in $todo; do mpif90 -cpp -O2 -I../include -c $f 2>/dev/null || left="$left $f"; done; [ -z "$left" ] && break; todo=$left; done \
    && ar rcs libiotk.a *.o)
fi
# (c) Yambo 5.2.4 (yambo + p2y). Serial make: parallel targets race in lib/qe_pseudo. Ydriver comes from a git clone (its tarball URL is refused).
Y="$BUILD/yambo_src/yambo-5.2.4-sio"   # --enable-hdf5-par-io=no: the system NetCDF cannot write in parallel (ndb.dipoles crash)
if [ ! -x "$Y/bin/yambo" ]; then
  mkdir -p "$BUILD/yambo_src" && cd "$BUILD/yambo_src"
  git clone -q --depth 1 --branch 5.2.4 https://github.com/yambo-code/yambo.git yambo-5.2.4-sio
  git clone -q --depth 1 --branch 1.4.2 https://github.com/yambo-code/Ydriver.git Ydriver-1.4.2 && tar czf "$Y/lib/archive/Ydriver-1.4.2.tar.gz" Ydriver-1.4.2
  I="$BUILD/iotk/S3DE/iotk/src"
  (cd "$Y" && ./configure FC=gfortran F77=gfortran MPIFC=mpif90 CC=gcc --enable-mpi --enable-open-mp=no --enable-hdf5-par-io=no \
    --enable-iotk --with-iotk-libs="-L$I -liotk" --with-iotk-libdir=$I --with-iotk-includedir=$I \
    --with-blas-libs=-lopenblas --with-lapack-libs=-lopenblas --with-fft-libs=-lfftw3 --with-fft-includedir=/usr/include \
    --with-netcdf-libs=-lnetcdf --with-netcdf-libdir=/usr/lib/x86_64-linux-gnu --with-netcdf-includedir=/usr/include \
    --with-netcdff-libs=-lnetcdff --with-netcdff-libdir=/usr/lib/x86_64-linux-gnu --with-netcdff-includedir=/usr/include \
    --with-hdf5-libs="-L/usr/lib/x86_64-linux-gnu/hdf5/openmpi -lhdf5_fortran -lhdf5" --with-hdf5-includedir=/usr/include/hdf5/openmpi \
    --with-libxc-path=/usr --with-scalapack-libs=-lscalapack-openmpi --with-blacs-libs=-lscalapack-openmpi --enable-par-linalg > configure.log 2>&1 \
    && make yambo > make_yambo.log 2>&1 && make p2y > make_p2y.log 2>&1)
  cd - > /dev/null
fi
date -u > "$BUILD/SETUP_DONE"   # marker: lets a new session see that this script completed
echo "export QE_BIN=$BUILD/qe/bin   # libxc build: $BUILD/qe_xc/bin"
echo "Wannier90: $BUILD/wannier90/wannier90.x"
echo "QE ready: $BUILD/qe/bin/pw.x ; pseudopotentials are already in dft/SrSn2As2/pseudo/"
