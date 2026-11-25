"""Si limits with the measured near-threshold yield (card variant lewis2025, src/analysis/si_table_lewis.py) vs p100K, same build and
analyses as the material limits (1 kg-yr pattern projection; n_e = 1-20 at 1e-3 e-/pix/day), light and heavy mediators.
Outputs data/benchmarks/integration/cpp_scan_Si_<med>_<analysis>_<variant>_v2026-11-25.json and prints the limit ratios."""
import json, os, sys
import numpy as np
R = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
I = os.path.join(R, 'integrations', 'ccdarksens'); sys.path.insert(0, I)
from run_cpp_trial import run, WORK, DE_EV   # noqa: E402
AN = {'pattern': 'scan_SrCd2Sb2_heavy_projection_1kgyear.json', 'ne20': 'scan_SrCd2Sb2_ne20_dc1e3_1kgyear.json'}
card = os.path.join(I, 'materials', 'Si_dmchain.json')
out = {}
for med in ('light', 'heavy'):
    for an, tmpl in AN.items():
        for v in ('p100K', 'lewis2025'):
            lab = f'Si_{med}_{an}_{v}_v2026-11-25'
            f = os.path.join(R, 'data', 'benchmarks', 'integration', f'cpp_scan_{lab}.json')
            if not os.path.exists(f):
                w = os.path.join(WORK, lab); os.makedirs(w, exist_ok=True)
                src = os.path.join(WORK, f'Si_{med}_rates_shared', f'rates_dE{DE_EV:g}')
                dst = os.path.join(w, f'rates_dE{DE_EV:g}')
                if os.path.isdir(src) and not os.path.exists(dst):
                    os.symlink(src, dst)
                run(card, lab, med, tmpl, workdir=w, out_json=f, variant=v)
                sh = os.path.join(WORK, f'Si_{med}_rates_shared')
                if not os.path.exists(sh):
                    os.makedirs(sh); os.symlink(os.path.realpath(dst), os.path.join(sh, f'rates_dE{DE_EV:g}'))
            out[(med, an, v)] = json.load(open(f))['result']
for med in ('light', 'heavy'):
    for an in AN:
        a, b = out[(med, an, 'p100K')], out[(med, an, 'lewis2025')]
        m = np.array(a['mchi_MeV']); x, y = np.array(a['sigma_UL_cm2']), np.array(b['sigma_UL_cm2'])
        ok = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
        q = y[ok] / x[ok]
        print(f'{med:5s} {an:7s} lewis2025/p100K: median {np.median(q):.3f}, max {q.max():.3f} at {m[ok][np.argmax(q)]:.3g} MeV; '
              f'lightest mass with a limit p100K {m[np.isfinite(x)&(x>0)].min():.3g} lewis {m[np.isfinite(y)&(y>0)].min():.3g} MeV')
