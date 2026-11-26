#!/bin/bash
# Rebuild the CCDarkSens C++ scanner for the dmchain limits stage (2026-11-17; ~15 min).
#   ROOT: micromamba env ~/opt/mamba/root/envs/ccd (conda-forge; micromamba itself from the conda-forge channel, micro.mamba.pm is blocked)
#   source: branch 'ccdarksens' of this repository, exported (the branch is never modified) to ~/work/ccd_build/src
#   + our elf backend (integrations/ccdarksens/python/ccdarkphys/elf), patch 0001 (grid generator 'elf' backend) and
#     patch 0002 (millicharge model), patch 0003 (material-dependent transport: collection_length_um, charge loss in the drift)
#   build: forced standard includes (upstream relies on macOS/libc++ transitive includes; GCC needs them explicitly)
# Usage: bash scripts/setup_ccdarksens.sh        (run from the repository root)
set -e
R=$(pwd); M=$HOME/opt/mamba; E=$M/root/envs/ccd; S=$HOME/work/ccd_build/src
if [ ! -x $M/bin/micromamba ]; then
  mkdir -p $M && curl -sSL https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.9.0-0.tar.bz2 | tar -xj -C $M bin/micromamba
fi
if [ ! -x $E/bin/root-config ]; then
  MAMBA_ROOT_PREFIX=$M/root $M/bin/micromamba create -y -n ccd -c conda-forge root nlohmann_json cmake cxx-compiler make python=3.12 numpy scipy h5py
fi
if [ ! -d $S/.git ]; then
  git fetch -q origin ccdarksens && mkdir -p $S && git archive origin/ccdarksens | tar -x -C $S
  (cd $S && git init -q . && git add -A && git -c user.email=ccd@local -c user.name=ccd commit -qm "ccdarksens branch export")
  cp -r $R/integrations/ccdarksens/python/ccdarkphys/elf $S/python/ccdarkphys/
  (cd $S && git apply $R/integrations/ccdarksens/patches/0001-grid-generator-elf-backend.patch \
         && git apply $R/millicharge/ccdarksens_plugin/0002-millicharge-model.patch \
         && git apply $R/integrations/ccdarksens/patches/0003-material-transport-collection.patch \
         && git apply $R/integrations/ccdarksens/patches/0004-lee-ne-pattern-spaces.patch \
         && git apply $R/integrations/ccdarksens/patches/0005-ne-templates.patch \
         && git apply $R/integrations/ccdarksens/patches/0006-depth-window-template-efficiency.patch \
         && git apply $R/integrations/ccdarksens/patches/0007-ne-migration-and-template-sum-rule.patch)
fi
FL="-include cmath -include vector -include string -include algorithm -include stdexcept -include limits -include numeric -include cstdint -include array -include memory -include map -include functional -include cstring"
mkdir -p $S/build && cd $S/build && PATH=$E/bin:$PATH cmake .. -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=$E -DCMAKE_CXX_FLAGS="$FL" > cmake.log \
  && PATH=$E/bin:$PATH make -j"$(nproc)" > make.log
ls $S/build/ccdarksens_scan_generic && echo "CCDarkSens ready: $S/build (ROOT python $E/bin/python)"
