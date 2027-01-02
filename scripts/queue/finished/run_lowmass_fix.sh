#!/bin/bash
# Low-mass fix (2026-10-29): rerun SrCd2Sb2 limits and the Si reference scans on the 0.1-1000 MeV grid with 0.01 eV spectra
# and explicit gap rows in P(n_e|E) (integrations/ccdarksens/run_cpp_trial.py).
. "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)/scripts/env.sh"   # DMT_REPO, DMT_WORK, DMT_OPT, ... (INSTALL.md)
cd $DMT_REPO
log=$DMT_WORK/lowmass_fix.log
echo "[$(date '+%F %T')] si start" >> $log
python3 - <<'PY' >> $log 2>&1 && echo "[$(date '+%F %T')] si done" >> $log || echo "[$(date '+%F %T')] si FAILED" >> $log
import sys, os; sys.path.insert(0, 'integrations/ccdarksens'); sys.path.insert(0, 'src')
from run_cpp_trial import run
from dmchain.stages import ANALYSES
from dmtargets.paths import expand as dmt_expand
import numpy as np
m = [round(float(x), 6) for x in np.geomspace(0.1, 1000, 41)]
grid = {'mchi_MeV': {'values': m}, 'sigma_e_cm2': {'logspace': {'start_exp': -46, 'stop_exp': -20, 'num': 105, 'endpoint': True}},
        'format': {'mchi': '.6f', 'sigma': '.1e'}}
for an, tag in (('pattern_lowdc', '_lq'), ('ne20_dc1e3', '_lq_ne20')):
    for med in ('heavy', 'light'):
        r = run('integrations/ccdarksens/materials/Si_dmchain.json', f'Si_{med}{tag}', med, ANALYSES[an],
                workdir=dmt_expand(f'~/work/ccd_trial/Si_{med}{tag}_lowmass'), grid=grid)
        print(an, med, 'ok', flush=True)
PY
echo "[$(date '+%F %T')] scs start" >> $log
(cd src && python3 -m dmchain run ../specs/SrCd2Sb2_ecut100_k886.yaml --only limits) >> $log 2>&1 && echo "[$(date '+%F %T')] scs done" >> $log || echo "[$(date '+%F %T')] scs FAILED" >> $log
echo "[$(date '+%F %T')] lowmass finished" >> $log
