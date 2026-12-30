#!/bin/bash
# Queue 31 (2026-11-26, user: "continue the work on diffusion, PCC and low-energy ionization and keep exploring improvements"):
#   1. PCC with the user's physics collection profile (Gumbel fit to 10/50/90 % at 1.7/3.1/4.0 um): src/analysis/si_pcc_profile.py
#   2. DM-appropriate Si yield: bulk cascade tables (no surface loss, q-resolved first pair) + Si limits -> Si reference band:
#      src/analysis/si_dm_bulk_table.py (needs the Si response package + DOS that queue 23 rebuilds)
# Needs CCDarkSens (queue 30 rebuilds it after a reset). Resumable; relaunched by resume_all.sh. Log ~/work/queue31.log
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
export OMP_NUM_THREADS=1; R=$DMT_REPO; cd $R
log(){ echo "[$(date -u +%F' '%T)] $*" >> $DMT_WORK/queue31.log; }
until [ -x $DMT_WORK/ccd_build/src/build/ccdarksens_scan_generic ] && [ -L $DMT_WORK/ccd_trial/Si_light_rates_shared/rates_dE0.01 ]; do sleep 120; done
if [ ! -f data/pcc/pcc_profile_ratios.json ]; then
  log "PCC physics-profile start"
  nice -n 5 python3 src/analysis/si_pcc_profile.py >> $DMT_WORK/q31.log 2>&1 && log "PCC physics-profile done" || log "PCC physics-profile FAILED (see $DMT_WORK/q31.log)"
fi
until [ -f $DMT_WORK/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5 ] && [ -f $DMT_WORK/yield_univ/Si_dosx.npz ]; do sleep 120; done
if [ ! -f data/benchmarks/si_reference_band.json ]; then
  log "Si bulk-cascade table + scans start"
  nice -n 5 python3 src/analysis/si_dm_bulk_table.py >> $DMT_WORK/q31.log 2>&1 && log "Si bulk-cascade done" || log "Si bulk-cascade FAILED (see $DMT_WORK/q31.log)"
fi
log "queue 31 finished"
