"""Halo-MCP limits through CCDarkSens (C++ profile likelihood, full detector response) from first-principles rates.

Targets: Si (dmchain DarkELF-recipe package, CCDarkSens Si card) and SrSn2Sb2 (dmchain new-material run, 32 meV).
Analyses: 'pattern_lowdc' (1 kg yr pattern projection, low dark current) and 'ne20_dc1e3' (n_e = 1-20, 1e-3 e-/pix/day).
Abundance modes: 'all_dm' (MCPs are all of the DM) and 'freeze_in' (irreducible frozen-in background, f = (Q/Q_relic)^2).
Output: millicharge/results/<target>_<analysis>_<mode>/result.json and millicharge/results/limits.json
Usage: python millicharge/scripts/run_limits.py [--targets Si,SrSn2Sb2] [--analyses pattern_lowdc] [--modes all_dm,freeze_in]
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand
import argparse, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..')
sys.path.insert(0, ROOT)
from mcp.rates import load_response
from mcp.ccdarksens import write_rate_grid, scan, REPO

W = dmt_expand('~/work/mcp')
TARGETS = {'Si': (dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5'),
                  os.path.join(REPO, 'integrations', 'ccdarksens', 'materials', 'Si_dmchain.json'), np.geomspace(0.3, 1000, 25)),
           'SrSn2Sb2': (dmt_expand('~/work/dmchain/SrSn2Sb2/newmat/SrSn2Sb2_newmat_lq.mrp.h5'),
                        dmt_expand('~/work/dmchain/SrSn2Sb2/newmat/ccdarksens/SrSn2Sb2.card.json'), np.geomspace(0.01, 1000, 31))}
ANALYSES = {'pattern_lowdc': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'ne20_dc1e3': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json'}
QS = np.geomspace(1e-14, 1e-6, 73)      # 9 per decade: signal steps x1.29 (Q^2) / x1.67 (Q^4); review 2026-11-03: 49 pts biased Q_UL ~5% low

ap = argparse.ArgumentParser()
ap.add_argument('--targets', default='Si,SrSn2Sb2'); ap.add_argument('--analyses', default='pattern_lowdc,ne20_dc1e3')
ap.add_argument('--modes', default='all_dm,freeze_in')
ap.add_argument('--variants', default='Si:cascade_mc,SrSn2Sb2:cascade_mc+cascade_mc_alt_rk+cascade_mc_alt_const',
                help='ionization variants of each material card (yield-model band)')
a = ap.parse_args()
res_f = os.path.join(ROOT, 'results', 'limits.json'); os.makedirs(os.path.dirname(res_f), exist_ok=True)
res = json.load(open(res_f)) if os.path.exists(res_f) else {}
VAR = {kv.split(':')[0]: kv.split(':')[1].split('+') for kv in a.variants.split(',')}
for t in a.targets.split(','):
    mrp, card, masses = TARGETS[t]
    resp = load_response(mrp)
    for mode in a.modes.split(','):
        rates = os.path.join(W, t, f'rates_{mode}')
        if not os.path.isdir(rates) or len(os.listdir(rates)) < len(masses) * len(QS):
            info = write_rate_grid(resp, t, masses, QS, rates, mode=mode)
            json.dump(info, open(os.path.join(W, t, f'rates_{mode}.json'), 'w'), indent=1)
        for an in a.analyses.split(','):
          for var in VAR.get(t, ['cascade_mc']):
            key = f'{t}|{an}|{mode}|{var}'
            out = scan(card, f'{t}_{an}_{mode}_{var}', masses, QS, rates, os.path.join(W, t, f'{an}_{mode}_{var}'), template=ANALYSES[an],
                       variant=var)
            res[key] = dict(mchi_MeV=out['mchi_MeV'], Q_UL=out['Q_UL'], response=os.path.basename(mrp), card=os.path.basename(card), variant=var)
            json.dump(res, open(res_f, 'w'), indent=1)
            ok = [(m, q) for m, q in zip(out['mchi_MeV'], out['Q_UL']) if q < 0.9 * QS[-1]]   # 1e-6 = grid ceiling (no limit)
            print(key, 'lightest %.3g MeV' % ok[0][0] if ok else '-', ' min Q %.2e' % min(q for _, q in ok) if ok else '', flush=True)
