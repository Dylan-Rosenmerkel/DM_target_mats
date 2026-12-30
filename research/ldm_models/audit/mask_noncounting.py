"""Apply run_limits.mask_noncounting to stored results (one-off for the 2026-12-15 dense-grid run; new runs apply it themselves).
Usage: python audit/mask_noncounting.py config[,config...]"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
names = sys.argv[1].split(',')
sys.argv = sys.argv[:1]
sys.path.insert(0, os.path.join(HERE, '..', 'scripts'))
import run_limits as RL                      # noqa: E402
from ldm import core                         # noqa: E402
res_f = os.path.join(HERE, '..', 'results', 'limits.json')
L = json.load(open(res_f))
for n in names:
    c = RL.CONFIGS[n]
    resp = core.RESPONSES[c.get('resp', 'default')]()
    upd = {}
    for k, d in L.items():
        if not k.startswith(n + '|') or not ('@p100K' in k or k == f'{n}|pattern_lowdc' or k == f'{n}|pattern_lowdc_classical'):
            continue
        an = k.split('|', 1)[1]
        upd[k] = d
        bad = RL.mask_noncounting(c, resp, an, d['mchi_MeV'], d['UL'])
        RL.apply_mask(upd, k, bad)
        print(k, 'masked', len(bad), f'(up to {max(bad):.3g} MeV)' if bad else '', flush=True)
    RL.save(res_f, upd)
