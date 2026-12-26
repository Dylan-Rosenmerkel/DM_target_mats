#!/bin/bash
# DFT / GW / LaTeX toolchain for a new machine (called by scripts/install.sh; can be run alone). Every location comes from
# scripts/env.sh (DMT_OPT, QE_BIN, YAMBO_BIN, GPAW_SETUP_PATH, GPAW_SL_SITE; override in local_env.sh). Idempotent: finished
# pieces are skipped.
#
#   bash scripts/setup_env.sh dft       system libraries; Quantum ESPRESSO 7.3.1 (+ a libxc build); Wannier90 3.1.0     ~25 min
#   bash scripts/setup_env.sh setups    GPAW PAW setups generated locally (PBE, PBEsol, semicore LDA)                      ~10 min
#   bash scripts/setup_env.sh gw        GPAW with ScaLAPACK/BLACS; IOTK; Yambo 5.2.4 (serial-I/O build)                  ~30 min
#   bash scripts/setup_env.sh latex     TeX Live packages used by latex/
#   bash scripts/setup_env.sh all
#
# System packages: apt (Debian/Ubuntu; uses sudo when not root) or Homebrew (macOS). Other Linux: install the equivalents of
# APT_* below by hand and re-run. Tested on Ubuntu 24.04 x86_64; the macOS paths are untested.
# Do NOT use the Ubuntu quantum-espresso 6.7 package: it crashes reading UPF v2 pseudopotentials.
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/scripts/env.sh"
B=$DMT_OPT; mkdir -p "$B"
JOBS=${DMT_JOBS:-$( (nproc || sysctl -n hw.ncpu) 2>/dev/null || echo 2)}
comps=("$@"); [ ${#comps[@]} -eq 0 ] && comps=(dft setups); [ "${comps[0]}" = all ] && comps=(dft setups gw latex)
has(){ for c in "${comps[@]}"; do [ "$c" = "$1" ] && return 0; done; return 1; }
say(){ echo "[setup_env] $*"; }
for c in "${comps[@]}"; do case $c in dft|setups|gw|latex) ;; *) say "unknown part '$c' (use dft, setups, gw, latex or all; the install directory is DMT_OPT, not an argument)"; exit 2;; esac; done
PY=${PYTHON:-python3}

# ---- system packages + where their libraries live
SUDO=""; [ "$(id -u)" != 0 ] && command -v sudo >/dev/null && SUDO=sudo
APT_DFT="gfortran gcc g++ make git curl openmpi-bin libopenmpi-dev libfftw3-dev libopenblas-dev liblapack-dev libxc-dev"
APT_GW="libscalapack-openmpi-dev libnetcdf-dev libnetcdff-dev libhdf5-openmpi-dev"
APT_TEX="texlive-latex-recommended texlive-latex-extra texlive-science texlive-fonts-recommended latexmk"
BREW_DFT="gcc open-mpi fftw openblas libxc git"
BREW_GW="scalapack netcdf netcdf-fortran hdf5-mpi"
pkgs(){   # pkgs <apt list> <brew list>
  if command -v apt-get >/dev/null; then
    $SUDO env DEBIAN_FRONTEND=noninteractive apt-get update -qq && $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq $1
  elif command -v brew >/dev/null; then brew install $2
  else say "no apt-get or brew: install these (or equivalents) by hand: $1"; fi
}
if [ "$(uname -s)" = Darwin ]; then
  HB=$(brew --prefix); PREFIX=$HB; LIBDIR=$HB/lib; INCDIR=$HB/include; HDF5_LIB=$LIBDIR; HDF5_INC=$INCDIR; SCALAPACK=scalapack
else
  PREFIX=/usr; TRIPLET=$(gcc -dumpmachine 2>/dev/null || echo x86_64-linux-gnu)
  LIBDIR=/usr/lib/$TRIPLET; [ -d "$LIBDIR" ] || LIBDIR=/usr/lib64; INCDIR=/usr/include
  HDF5_LIB=$LIBDIR/hdf5/openmpi; HDF5_INC=$INCDIR/hdf5/openmpi; SCALAPACK=scalapack-openmpi
fi

# ======================================================================== dft
if has dft; then
  pkgs "$APT_DFT" "$BREW_DFT"
  QE=$(dirname "$QE_BIN")
  if [ ! -x "$QE_BIN/pw.x" ]; then
    say "Quantum ESPRESSO 7.3.1 -> $QE"
    git clone -q --depth 1 --branch qe-7.3.1 https://github.com/QEF/q-e.git "$QE"
    (cd "$QE" && ./configure MPIF90=mpif90 --with-scalapack=no > configure.log 2>&1 && make -j"$JOBS" pw ph pp > make.log 2>&1)
  fi
  if [ ! -x "$QE_BIN/pwcond.x" ]; then       # PWCOND (tunnel-barrier complex bands). The patch fixes a heap overflow in
    say "PWCOND (QE 7.3.1, patched) -> $QE_BIN/pwcond.x"   # compbs_2 when inner orbitals outnumber 2*(n2d+nocros) (Al2O3)
    (cd "$QE" && { patch -s -N -p1 < "$DMT_REPO/scripts/patches/qe731_pwcond_compbs2.patch" || true; } && make -j"$JOBS" pwcond > make_cond.log 2>&1)
  fi
  QX=$(dirname "$QE_XC_BIN")
  if [ ! -x "$QE_XC_BIN/pw.x" ]; then       # second build with libxc (r2SCAN, mBJ/TB09 meta-GGAs)
    say "Quantum ESPRESSO 7.3.1 + libxc -> $QX"
    git clone -q --depth 1 --branch qe-7.3.1 https://github.com/QEF/q-e.git "$QX"
    (cd "$QX" && ./configure MPIF90=mpif90 --with-scalapack=no --with-libxc --with-libxc-prefix="$LIBDIR" \
        --with-libxc-include="$INCDIR" > configure.log 2>&1 \
     && sed -i.bak "s#-L$LIBDIR/lib #-L$LIBDIR #" make.inc && make -j"$JOBS" pw > make.log 2>&1)
  fi
  W90=$(dirname "$WANNIER90_X")
  if [ ! -x "$WANNIER90_X" ]; then          # pw2wannier90.x is part of the QE "pp" target above
    say "Wannier90 3.1.0 -> $W90"
    git clone -q --depth 1 --branch v3.1.0 https://github.com/wannier-developers/wannier90.git "$W90"
    (cd "$W90" && cp config/make.inc.gfort make.inc && make -j"$JOBS" wannier post > make.log 2>&1)
  fi
  if [ ! -x "$QE_BIN/epw.x" ]; then          # EPW (electron-phonon, phonon-assisted absorption; dft/Si_epw). Its Wannier library is
    say "EPW (QE 7.3.1) -> $QE_BIN/epw.x"       # built from the same Wannier90 source (the QE submodule is empty in a --depth 1 clone)
    [ -n "$(ls -A "$QE/external/wannier90" 2>/dev/null)" ] || cp -r "$W90/." "$QE/external/wannier90/"
    (cd "$QE" && make -j"$JOBS" epw > make_epw.log 2>&1)
  fi
fi

# ======================================================================== setups (needs the dft Python packages: gpaw)
if has setups; then
  command -v gpaw-setup >/dev/null || { say "gpaw-setup not found: run 'pip install -e .[dft]' first (scripts/install.sh dft)"; exit 1; }
  S=$GPAW_SETUP_PATH; mkdir -p "$S"
  say "GPAW setups -> $S"
  (cd "$S" && for el in Sr Sn As In Sb Pb Te Bi Se Cd Si; do [ -f $el.PBE ] || gpaw-setup $el -f PBE > gen_$el.log 2>&1; done
   for el in Ga Ge; do [ -f $el.PBE ] || gpaw-setup $el -f PBE -c '[Ar]' > gen_${el}_3d.log 2>&1; done
   for el in Sr Sn As Cd Sb; do [ -f $el.PBEsol ] || gpaw-setup $el -f PBEsol > gen_${el}_pbesol.log 2>&1; done)
  # TB09 always loads LDA setups; the stock ones freeze Ga/Ge/As/Se 3d and Te 4d -> semicore LDA set (plan E6)
  SC=$DMT_OPT/gpaw-setups-lda-sc; mkdir -p "$SC"
  (cd "$SC" && for el in Ga Ge As Se; do [ -f $el.LDA ] || gpaw-setup $el -f LDA -c '[Ar]' > gen_$el.log 2>&1; done
   [ -f Te.LDA ] || gpaw-setup Te -f LDA -c '[Kr]' > gen_Te.log 2>&1)
fi

# ======================================================================== gw
if has gw; then
  pkgs "$APT_DFT $APT_GW" "$BREW_DFT $BREW_GW"
  # (a) GPAW with ScaLAPACK/BLACS in its own directory (PYTHONPATH=$GPAW_SL_SITE): block-distributed full-frequency G0W0.
  #     --no-cache-dir: otherwise pip reuses the cached stock wheel (no BLACS).
  if [ ! -d "$GPAW_SL_SITE/gpaw" ]; then
    D=$(dirname "$GPAW_SL_SITE"); mkdir -p "$D"
    say "GPAW 26.7.0 with ScaLAPACK -> $GPAW_SL_SITE"
    cat > "$D/siteconfig.py" <<EOF
mpi = True
compiler = 'mpicc'
libraries = ['xc', 'openblas', 'fftw3', '$SCALAPACK']
library_dirs = ['$LIBDIR']
include_dirs = ['$INCDIR']
scalapack = True
fftw = True
EOF
    GPAW_CONFIG="$D/siteconfig.py" $PY -m pip install -q --no-cache-dir --no-deps --no-binary gpaw --target "$GPAW_SL_SITE" gpaw==26.7.0
  fi
  # (b) IOTK (Yambo's UPF reader; Yambo's own download is a Git-LFS file some proxies refuse): from the QE 6.6 archive
  I=$DMT_OPT/iotk/S3DE/iotk/src
  if [ ! -f "$I/libiotk.a" ]; then
    say "IOTK -> $I"
    [ -d "$DMT_OPT/qe66" ] || git clone -q --depth 1 --branch qe-6.6 --filter=blob:none --sparse https://github.com/QEF/q-e.git "$DMT_OPT/qe66"
    (cd "$DMT_OPT/qe66" && git sparse-checkout set archive install)
    mkdir -p "$DMT_OPT/iotk" && (cd "$DMT_OPT/iotk" && tar xzf "$DMT_OPT/qe66/archive/iotk-1.2.beta.tar.gz" \
      && cp "$DMT_OPT/qe66/install/iotk_config.h" S3DE/iotk/include/ && cd S3DE/iotk/src \
      && todo=$(ls *.f90 | grep -v -x -f <(grep -l -i '^ *program' *.f90)) \
      && for pass in $(seq 15); do left=""; for f in $todo; do mpif90 -cpp -O2 -I../include -c $f 2>/dev/null || left="$left $f"; done; [ -z "$left" ] && break; todo=$left; done \
      && ar rcs libiotk.a *.o)
  fi
  # (c) Yambo 5.2.4 (yambo + p2y), serial make (parallel targets race in lib/qe_pseudo); Ydriver from git (its tarball URL is
  #     refused by some proxies). --enable-hdf5-par-io=no: the distribution NetCDF cannot write in parallel (ndb.dipoles crash).
  Y=$(dirname "$YAMBO_BIN")
  if [ ! -x "$YAMBO_BIN/yambo" ]; then
    say "Yambo 5.2.4 -> $Y"
    mkdir -p "$(dirname "$Y")"
    git clone -q --depth 1 --branch 5.2.4 https://github.com/yambo-code/yambo.git "$Y"
    T=$(mktemp -d); git clone -q --depth 1 --branch 1.4.2 https://github.com/yambo-code/Ydriver.git "$T/Ydriver-1.4.2"
    (cd "$T" && tar czf "$Y/lib/archive/Ydriver-1.4.2.tar.gz" Ydriver-1.4.2); rm -rf "$T"
    (cd "$Y" && ./configure FC=gfortran F77=gfortran MPIFC=mpif90 CC=gcc --enable-mpi --enable-open-mp=no --enable-hdf5-par-io=no \
      --enable-iotk --with-iotk-libs="-L$I -liotk" --with-iotk-libdir=$I --with-iotk-includedir=$I \
      --with-blas-libs=-lopenblas --with-lapack-libs=-lopenblas --with-fft-libs=-lfftw3 --with-fft-includedir=$INCDIR \
      --with-netcdf-libs=-lnetcdf --with-netcdf-libdir=$LIBDIR --with-netcdf-includedir=$INCDIR \
      --with-netcdff-libs=-lnetcdff --with-netcdff-libdir=$LIBDIR --with-netcdff-includedir=$INCDIR \
      --with-hdf5-libs="-L$HDF5_LIB -lhdf5_fortran -lhdf5" --with-hdf5-includedir=$HDF5_INC \
      --with-libxc-path=$PREFIX --with-scalapack-libs=-l$SCALAPACK --with-blacs-libs=-l$SCALAPACK --enable-par-linalg > configure.log 2>&1 \
      && make yambo > make_yambo.log 2>&1 && make p2y > make_p2y.log 2>&1)
  fi
fi

# ======================================================================== latex
if has latex; then
  if [ "$(uname -s)" = Darwin ]; then say "macOS: install MacTeX (https://tug.org/mactex/) or 'brew install --cask mactex-no-gui'"
  else pkgs "$APT_TEX" ""; fi
fi

date -u > "$DMT_OPT/SETUP_DONE_${comps[*]// /_}"   # marker: lets a new session see what completed
say "done: ${comps[*]}  (paths: python -m dmtargets.paths)"
