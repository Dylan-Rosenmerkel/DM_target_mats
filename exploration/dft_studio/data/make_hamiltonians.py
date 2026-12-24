"""Writes studio/hamiltonians/gallery.json: the order, the labels and a small picture of the bands of every Hamiltonian that comes with Studio.

PYTHONPATH=. python data/make_hamiltonians.py"""

import json
import os

import numpy as np

from studio import own_hamiltonians as H

ORDER = [  # id, labels; the first ones change a run, the others start from nothing
    ('field_and_strain', ['any run']),
    ('exchange_on_atoms', ['any run', 'magnet']),
    ('superconductor', ['any run', 'superconductor']),
    ('magnetic_field', ['any layer', 'Landau levels']),
    ('honeycomb', ['layer', 'topological']),
    ('chain', ['chain', 'topological']),
    ('majorana_wire', ['chain', 'superconductor']),
    ('topological_crystal', ['crystal', 'topological']),
    ('square_in_field', ['layer', 'Landau levels']),
    ('repulsion', ['layer', 'magnet']),
]
BASE = 'example-MoS2-berry'
POINTS, MOST = 48, 24


def picture(i):
    """The bands around the gap, from 0 to 1 along the path and in energy: [[y at each momentum] for each band], and how many of them are filled."""
    source = H.text(i)
    h, _ = H.run(source, None, BASE)
    gap, zero = H.level_of(h)
    e = np.sort(h.bands(H.way(h, POINTS)[0]) - zero, axis=1)
    n = int(round(h.filled))
    first, last = max(0, n - MOST // 2), min(h.n, n + MOST // 2)
    e = e[:, first:last]
    room = max(1.5 * gap['gap'], 0.35 * np.ptp(e))
    lo, hi = max(e.min(), gap['gap'] / 2 - room), min(e.max(), gap['gap'] / 2 + room)
    y = (e - lo) / (hi - lo)
    keep = [b for b in range(y.shape[1]) if (y[:, b] < 1).any() and (y[:, b] > 0).any()]
    return {
        'bands': np.round(np.clip(y[:, keep], -0.2, 1.2), 3).T.tolist(),
        'filled': sum(b < n - first for b in keep),
        'metal': gap['metal'],
    }


if __name__ == '__main__':
    out = [{'id': i, 'tags': tags, 'picture': picture(i)} for i, tags in ORDER]
    with open(os.path.join(H.GALLERY, 'gallery.json'), 'w') as f:
        json.dump(out, f, separators=(',', ':'))
        f.write('\n')
    print(len(out), 'Hamiltonians')
