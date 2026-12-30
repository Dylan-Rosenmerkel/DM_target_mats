import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import vfeas as F  # noqa: E402


def bonds(cell, sym, f, cut=2.5):
    sh = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]) @ cell; r = f @ cell
    d = np.linalg.norm(r[None] + sh[:, None] - r[:, None, None], axis=3); return [sorted(sym[j] for (q, j), x in np.ndenumerate(d[i]) if .1 < x < cut) for i in range(len(sym))]


def test_film():
    c, s, f = F.film_cell(5.52); nn = bonds(c, s, f)
    for e, x in zip(s, nn):
        assert x == {'V': ['Fe'] * 4, 'Fe': ['As'] * 4 + ['V'] * 4, 'As': ['Fe'] * 4}[e]


def test_stack():
    c, s, f, p = F.stack(5.52); n = {e: s.count(e) for e in set(s)}; assert n == dict(Si=16, Fe=8, V=8, As=8)
    net = [i for i, e in enumerate(s) if e != 'V']; assert 5 * n['V'] + 5 * n['As'] - 2 * n['Fe'] + 4 * n['Si'] == 4 * len(net)      # closed shells
    nn = bonds(c, s, f)
    assert all(sum(q != 'V' for q in nn[i]) == 4 for i in net) and all(4 >= nn[i].count('Fe') + nn[i].count('Si') == 4 for i, e in enumerate(s) if e == 'V')
