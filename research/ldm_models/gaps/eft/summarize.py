"""Headline table from gaps/eft/limits.json: coupling limits at 3/5/10/15/30/100/1000 MeV (log-log interpolation where a mass is not on
the grid) for every configuration, ratio after/before, and the anapole thermal-target crossing range (projection below
0.1 GeV^-2 (10 MeV/m)). Output: gaps/eft/headline.json.  Run: python -I gaps/eft/summarize.py"""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, 'limits.json')))
HEAD = [3.0, 5.0, 10.0, 15.0, 30.0, 100.0, 1000.0]
CFG = ['before', 'tail', 'current', 'after', 'low', 'high']


def at(key, m):
    d = R.get(key)
    if not d:
        return None
    p = [(x, c) for x, c in zip(d['mchi_MeV'], d['coupling']) if c]
    if not p:
        return None
    x, c = np.log(np.array(p)).T
    lm = np.log(m)
    if lm < x[0] - 1e-9 or lm > x[-1] + 1e-9:
        return None
    return float(np.exp(np.interp(lm, x, c)))


def crossing(key, fine=np.geomspace(1, 1000, 3001)):
    v = np.array([at(key, m) or np.inf for m in fine])
    r = v / (0.1 * 10 / fine)
    below = fine[r < 1]
    return dict(range_MeV=[float(below[0]), float(below[-1])] if len(below) else None, min_ratio=float(r.min()),
                m_at_min=float(fine[np.argmin(r)]))


out = dict(masses_MeV=HEAD, table={}, thermal={})
for model in ('magnetic_dipole', 'anapole'):
    for kind in ('damicm2025', 'snolab2023', 'proj_p100K', 'proj_p100K_classical'):
        for c in CFG:
            out['table'][f'{model}|{c}|{kind}'] = [at(f'{model}|{c}|{kind}', m) for m in HEAD]
for c in CFG:
    out['thermal'][c] = crossing(f'anapole|{c}|proj_p100K')
json.dump(out, open(os.path.join(HERE, 'headline.json'), 'w'), indent=1)
f = lambda v: f'{v:9.2e}' if v else '      -  '
for model in ('magnetic_dipole', 'anapole'):
    for kind in ('damicm2025', 'snolab2023', 'proj_p100K', 'proj_p100K_classical'):
        print(f'\n{model} {kind}   m = ' + ' '.join(f'{m:9g}' for m in HEAD))
        for c in CFG:
            print(f'  {c:8s}' + ' '.join(f(v) for v in out['table'][f'{model}|{c}|{kind}']))
        b, a = out['table'][f'{model}|before|{kind}'], out['table'][f'{model}|after|{kind}']
        print('  after/before ' + ' '.join(f'{y / x:9.3f}' if (x and y) else '      -  ' for x, y in zip(b, a)))
print('\nanapole thermal target (projection):')
for c, v in out['thermal'].items():
    print(f'  {c:8s} {v}')
