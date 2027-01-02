#!/bin/bash
# Waits for the C(T,n) map (25 direct + 25 PA files), the mobility and BGN T-scans, then runs ctn_fit.py and pcc_vs_T.py.
cd "$(dirname "$0")"; source ../../../scripts/env.sh >/dev/null 2>&1
R=../results
until [ $(ls $R/auger_pa_ctn_*.json 2>/dev/null | wc -l) -ge 25 ] && [ $(ls $R/auger_direct_ctn_*.json 2>/dev/null | wc -l) -ge 25 ] \
      && [ -f $R/hole_mobility_fp_mott_Tscan.json ] && python3 -c "import json,sys; sys.exit(0 if len(json.load(open('$R/bgn_rpa_Tscan.json'))['T'])==5 else 1)" 2>/dev/null \
      && ! pgrep -u $USER -f "run_bgn.py|run_mobility.py|coulomb_enh.py" >/dev/null && [ -f $R/coulomb_enh_fine.json ]; do sleep 120; done
python ctn_fit.py && python pcc_vs_T.py && echo PIPELINE_DONE
