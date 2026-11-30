#!/bin/bash
# Build the CCDarkSens C++ scanner (profile-likelihood limits; used by the PCC / 210Pb-210Bi limit scans, the dmchain limits stage
# and the millicharge limits). ~15 min the first time (ROOT download ~1 GB), idempotent afterwards.
#
#   ROOT     : conda-forge env "ccd" (root, nlohmann_json, cmake, compilers, python + numpy/scipy/h5py) under $MAMBA_ROOT.
#              Uses micromamba/mamba/conda from PATH if there is one, else downloads micromamba into $MAMBA_ROOT/bin.
#   source   : branch 'ccdarksens' of this repository (never modified: it is exported with `git archive`), or an existing
#              CCDarkSens checkout given as CCDARKSENS_SRC=/path (copied, not modified), into $CCD.
#              + our ELF backend (integrations/ccdarksens/python/ccdarkphys/elf) and patches 0001-0007
#              (integrations/ccdarksens/patches, millicharge/ccdarksens_plugin).
#   build    : $CCD/build/ccdarksens_scan_generic. Standard headers are force-included (upstream relies on libc++ transitive
#              includes; GCC needs them explicitly; harmless with clang).
#
# Usage (from anywhere):  bash scripts/setup_ccdarksens.sh [--rebuild] [--test]
#   --rebuild : re-export the source and re-apply the patches (after a patch changed)
#   --test    : run a 3-mass Si scan through the full chain afterwards (scripts/smoke_test.sh ccdarksens)
# Locations come from scripts/env.sh (DMT_OPT, DMT_WORK, MAMBA_ROOT, CCD, ROOTPY); set them in local_env.sh to change.
set -euo pipefail
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/scripts/env.sh"
REBUILD=0; TEST=0
for a in "$@"; do case "$a" in --rebuild) REBUILD=1;; --test) TEST=1;; *) echo "unknown option $a"; exit 2;; esac; done
R=$DMT_REPO; S=$CCD; ENVP=$(dirname "$(dirname "$ROOTPY")")     # env prefix: .../envs/ccd
JOBS=${DMT_JOBS:-$( (nproc || sysctl -n hw.ncpu) 2>/dev/null || echo 2)}
say(){ echo "[setup_ccdarksens] $*"; }

# ---- 1. a conda-forge package manager
PM=""
for c in micromamba mamba conda; do command -v $c >/dev/null 2>&1 && { PM=$(command -v $c); break; }; done
if [ -z "$PM" ] && [ -x "$MAMBA_ROOT/bin/micromamba" ]; then PM=$MAMBA_ROOT/bin/micromamba; fi
if [ -z "$PM" ]; then
  case "$(uname -s)-$(uname -m)" in
    Linux-x86_64) PLAT=linux-64;; Linux-aarch64) PLAT=linux-aarch64;; Darwin-arm64) PLAT=osx-arm64;; Darwin-x86_64) PLAT=osx-64;;
    *) echo "unsupported platform $(uname -s)-$(uname -m): install micromamba by hand and re-run"; exit 1;;
  esac
  mkdir -p "$MAMBA_ROOT/bin"; say "downloading micromamba ($PLAT)"
  # official endpoint first; the conda-forge package as a fallback (some networks block micro.mamba.pm)
  curl -fsSL "https://micro.mamba.pm/api/micromamba/$PLAT/latest" | tar -xj -C "$MAMBA_ROOT" bin/micromamba 2>/dev/null \
    || curl -fsSL "https://conda.anaconda.org/conda-forge/$PLAT/micromamba-2.9.0-0.tar.bz2" | tar -xj -C "$MAMBA_ROOT" bin/micromamba
  PM=$MAMBA_ROOT/bin/micromamba
fi
say "package manager: $PM"

# ---- 2. the ROOT environment (created at the prefix ROOTPY points into)
if [ ! -x "$ENVP/bin/root-config" ]; then
  say "creating ROOT env at $ENVP"
  PKGS="root nlohmann_json cmake cxx-compiler make python=3.12 numpy scipy h5py pyyaml"
  case "$(basename "$PM")" in
    micromamba) MAMBA_ROOT_PREFIX="$MAMBA_ROOT/root" "$PM" create -y -p "$ENVP" -c conda-forge $PKGS;;
    *)          "$PM" create -y -p "$ENVP" -c conda-forge $PKGS;;
  esac
fi

# ---- 3. source tree + our backend + patches
if [ $REBUILD = 1 ] && [ -d "$S" ]; then say "removing $S (--rebuild)"; rm -rf "$S"; fi
if [ ! -d "$S/.git" ]; then
  mkdir -p "$S"
  if [ -n "${CCDARKSENS_SRC:-}" ]; then
    say "copying CCDarkSens from $CCDARKSENS_SRC"; (cd "$CCDARKSENS_SRC" && git archive HEAD) | tar -x -C "$S"
  else
    say "exporting branch ccdarksens of this repository"
    git -C "$R" fetch -q origin ccdarksens 2>/dev/null || true
    REF=$(git -C "$R" rev-parse -q --verify origin/ccdarksens || git -C "$R" rev-parse -q --verify ccdarksens || true)
    [ -n "$REF" ] || { echo "no 'ccdarksens' branch found (git fetch origin ccdarksens), and CCDARKSENS_SRC not set"; exit 1; }
    git -C "$R" archive "$REF" | tar -x -C "$S"
  fi
  (cd "$S" && git init -q . && git add -A && git -c user.email=ccd@local -c user.name=ccd commit -qm "CCDarkSens export")
  cp -r "$R/integrations/ccdarksens/python/ccdarkphys/elf" "$S/python/ccdarkphys/"
  for p in "$R/integrations/ccdarksens/patches/0001-grid-generator-elf-backend.patch" \
           "$R/millicharge/ccdarksens_plugin/0002-millicharge-model.patch" \
           "$R"/integrations/ccdarksens/patches/000[3-9]-*.patch; do
    say "patch $(basename "$p")"; (cd "$S" && git apply "$p")
  done
  (cd "$S" && git add -A && git -c user.email=ccd@local -c user.name=ccd commit -qm "dmtargets backend + patches")
fi

# ---- 4. build
FL="-include cmath -include vector -include string -include algorithm -include stdexcept -include limits -include numeric -include cstdint -include array -include memory -include map -include functional -include cstring"
mkdir -p "$S/build"
( cd "$S/build" && export PATH="$ENVP/bin:$PATH" \
  && cmake .. -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$ENVP" -DCMAKE_CXX_FLAGS="$FL" > cmake.log 2>&1 \
  && make -j"$JOBS" > make.log 2>&1 ) || { echo "build failed: see $S/build/cmake.log and make.log"; exit 1; }
[ -x "$S/build/ccdarksens_scan_generic" ] || { echo "build finished but ccdarksens_scan_generic is missing"; exit 1; }
"$ROOTPY" -c "import ROOT" || { echo "ROOT python at $ROOTPY cannot import ROOT"; exit 1; }
say "ready: $S/build/ccdarksens_scan_generic (ROOT python $ROOTPY)"
[ $TEST = 1 ] && bash "$R/scripts/smoke_test.sh" ccdarksens
exit 0
