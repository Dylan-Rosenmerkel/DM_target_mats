"""Research path 2, first step: does a multi-pixel PATTERN analysis separate back-side PCC events from signal?

For 2-5 e- events sigma_xy cannot be measured per event, but the pattern the charge lands in carries the depth information: back-side
clouds (sigma ~ 1.5 px) prefer the extended patterns (11, 21, 111, ...), signal (depth-averaged, ~0.7-0.9 px at mid-depth) the single
pixel. CCDarkSens' PatternResponseFold already fits a vector of pattern bins; patch 0006 gives the PCC template its own back-side
P(pattern | n_e). Here: experiment.observable_bins = "pattern" with
  roi 'srdm'  : DAMIC-M's multi-pixel set [11, 21, 111, 31, 22, 211]
  roi 'all'   : that set plus the single pixels [2, 3, 4, 5]
baseline (no PCC) vs back-surface 210Pb PCC (w = 3.1 um template, back-side table eff_back_w3.1.csv), light and heavy mediators,
p100K yield, 1 kg-yr projection settings otherwise. Compare the limit ratios with the n_e-mode result (x1.91 / x1.82).
Output: data/benchmarks/integration/cpp_scan_Si_<med>_pm<roi>_<case>.json, data/pcc/pcc_pattern_mode_ratios.json.
"""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I)
from run_cpp_trial import run, WORK, DE_EV, tn_tag   # noqa: E402

TPL = os.path.join(R, 'data', 'pcc', 'pcc_template_pb210_w3.1.csv')
EFF = os.path.join(R, 'data', 'pcc', 'eff_back_w3.1.csv')
ROI = {'srdm': [11, 21, 111, 31, 22, 211], 'all': [2, 3, 4, 5, 11, 21, 111, 31, 22, 211]}
card = os.path.join(I, 'materials', 'Si_dmchain.json')
summary = {}
for med in ('light', 'heavy'):
    for roi, codes in ROI.items():
        res = {}
        for case in ('base', 'pcc'):
            lab = f'Si_{med}_pm{roi}_{case}' + (tn_tag() if case == 'pcc' else '')
            f = os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_{lab}.json')
            if not os.path.exists(f):
                s = json.load(open(os.path.join(I, 'configs', 'scan_SrCd2Sb2_heavy_projection_1kgyear.json')))
                s['experiment'].update(observable_bins='pattern', pattern_roi=codes)
                if case == 'pcc':
                    s['backgrounds']['ne_templates'] = [{'csv': TPL, 'scale': 1.0, 'efficiency_csv': EFF}]
                t = f'_pm{roi}_{case}.json'; json.dump(s, open(os.path.join(I, 'configs', t), 'w'), indent=1)
                w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
                src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}'); dst = os.path.join(w, f'rates_dE{DE_EV:g}')
                if os.path.isdir(src) and not os.path.exists(dst):
                    os.symlink(os.path.realpath(src), dst)
                run(card, lab, med, t, workdir=w, out_json=f, variant='p100K')
            res[case] = json.load(open(f))['result']
        m = np.array(res['base']['mchi_MeV']); x = np.array(res['base']['sigma_UL_cm2']); y = np.array(res['pcc']['sigma_UL_cm2'])
        ok = (m > 0.3) & (x < 1e-27) & np.isfinite(y)
        nm = json.load(open(os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_Si_{med}_pattern_p100K_v2026-11-25.json')))['result']
        xn = np.array(nm['sigma_UL_cm2'])
        summary[f'{med}_{roi}'] = dict(pcc_ratio_median=float(np.median(y[ok] / x[ok])), pcc_ratio_max=float(np.max(y[ok] / x[ok])),
                                       base_vs_ne_mode_median=float(np.median(x[ok] / xn[ok])),
                                       pcc_vs_ne_mode_nopcc_median=float(np.median(y[ok] / xn[ok])))
        print(f'{med:5s} pattern roi {roi:4s}: 210Pb PCC ratio median {summary[f"{med}_{roi}"]["pcc_ratio_median"]:.2f} '
              f'(max {summary[f"{med}_{roi}"]["pcc_ratio_max"]:.2f}); baseline / n_e-mode baseline {summary[f"{med}_{roi}"]["base_vs_ne_mode_median"]:.2f}; '
              f'with PCC / n_e-mode no-PCC {summary[f"{med}_{roi}"]["pcc_vs_ne_mode_nopcc_median"]:.2f}', flush=True)
json.dump(summary, open(os.path.join(R, 'data', 'pcc', 'pcc_pattern_mode_ratios' + tn_tag() + '.json'), 'w'), indent=1)
