"""Writes studio/hamiltonians/gallery.json: the order, the labels and a small picture of the bands of every Hamiltonian that comes with Studio.

PYTHONPATH=. python data/make_hamiltonians.py"""

import json
import os

import numpy as np

from studio import own_hamiltonians as H
from studio import pictures

ORDER = [  # id, labels; the first ones change a run, the others start from nothing
    ('field_and_strain', ['field', 'strain', 'voltage']),
    ('exchange_on_atoms', ['magnetism']),
    ('superconductor', ['pairing']),
    ('magnetic_field', ['layers', 'Landau levels']),
    ('honeycomb', ['layer', 'topological']),
    ('chain', ['chain', 'topological']),
    ('majorana_wire', ['chain', 'superconductor']),
    ('topological_crystal', ['crystal', 'topological']),
    ('square_in_field', ['layer', 'Landau levels']),
    ('repulsion', ['layer', 'magnetism']),
]
BASE = 'example-MoS2-berry'
MOST = 24  # bands


def picture(i):
    """What miniature() in picture.js draws: the bands around the gap as lines of integers from 0 to 1000, sorted into filled and empty ones."""
    h, _ = H.run(H.text(i), None, BASE)
    gap, zero = H.level_of(h)
    k, x, _ = H.way(h, 48)
    e = np.sort(h.bands(k) - zero, axis=1)
    n = int(round(h.filled))
    e, n = e[:, max(0, n - MOST // 2) : n + MOST // 2], min(n, MOST // 2)
    lo, hi = max(e.min(), gap['gap'] / 2 - 0.35 * np.ptp(e)), min(e.max(), gap['gap'] / 2 + 0.35 * np.ptp(e))
    if gap['gap'] > 0.2 * (hi - lo):  # room on both sides of a wide gap
        lo, hi = max(e.min(), -1.2 * gap['gap']), min(e.max(), 2.2 * gap['gap'])
    out = {'filled': [], 'empty': []}
    for b in range(e.shape[1]):
        inside = np.where((e[:, b] >= lo) & (e[:, b] <= hi), e[:, b], np.nan)
        jumps = np.flatnonzero(np.diff(x) < 1e-9) + 1  # the path goes on somewhere else: lift the pen
        inside, at = np.insert(inside, jumps, np.nan), np.insert(np.arange(len(x)), jumps, 0)
        for part in np.ma.clump_unmasked(np.ma.masked_invalid(inside)):
            part = at[part]
            if len(part) > 1:
                line = pictures._box(x[part], e[part, b], (x[0], x[-1]), (lo, hi))
                out['filled' if b < n else 'empty'].append(line)
    return {'line': out['filled'] + out['empty']} if gap['metal'] else out


if __name__ == '__main__':
    out = [{'id': i, 'tags': tags, 'picture': picture(i)} for i, tags in ORDER]
    with open(os.path.join(H.GALLERY, 'gallery.json'), 'w') as f:
        json.dump(out, f, separators=(',', ':'))
        f.write('\n')
    print(len(out), 'Hamiltonians')
