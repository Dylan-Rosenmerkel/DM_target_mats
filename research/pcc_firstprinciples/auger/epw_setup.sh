#!/bin/bash
# Phonon-assisted Auger, step 1: electron-phonon coupling of Si for CONDUCTION and valence states, in the Wannier representation.
# Steps 1-4 of dft/Si_epw/run_si_epw.sh (SCF, DFPT on NQ^3, NSCF on NK^3 without symmetry, EPW wannierize sp3 x 8 + epwwrite),
# The Wannier-gauge Bloch functions for the Coulomb matrix elements are rebuilt from the nscf wavefunctions and EPW's own
# rotation matrices (si.ukk), not from wannier_plot (which rephases each function). On a 12^3 / 6^3 grid: the 8^3 grids of the diffusion work put the conduction minimum in the wrong place (m_l 0.34 vs 0.92).
# Work dir $DMT_WORK/pcc_fp/epw_si12 (own copy; nothing of the diffusion work is touched). Usage: bash auger/epw_setup.sh [NP]
set -euo pipefail
: "${DMT_REPO:?source scripts/env.sh first}"
NP=${1:-8}
SRC=$DMT_REPO/dft/Si_epw/run_si_epw.sh
TMP=$DMT_WORK/pcc_fp/run_si_epw_auger.sh
mkdir -p $DMT_WORK/pcc_fp
sed -e '/^# 5. EPW part 2/,$d' \
    -e 's#^\. "\$(cd "\$(dirname "\${BASH_SOURCE\[0\]}")/../.." \&\& pwd)/scripts/env.sh"#. "$DMT_REPO/scripts/env.sh"#' \
    -e 's#^W=\$DMT_WORK/epw/Si;#W=$DMT_WORK/pcc_fp/epw_si12;#' \
    $SRC > $TMP
grep -q 'pcc_fp/epw_si12' $TMP || { echo "work-dir substitution failed"; exit 1; }
grep -q '^\. "\$DMT_REPO/scripts/env.sh"' $TMP || { echo "env substitution failed"; exit 1; }
NK=12 NQ=6 bash $TMP $NP
echo DONE
