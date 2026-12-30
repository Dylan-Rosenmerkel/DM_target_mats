import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import hh_stability as H  # noqa: E402


def near(kind, i, cut, v=39.6):
    cell, sym, f = H.structure(kind, ('Ti', 'Ni', 'Si'), v); sh = np.array([(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]) @ cell; r = f @ cell
    d = np.linalg.norm(r[None] + sh[:, None] - r[i], axis=2); return sorted((round(float(x), 2), sym[j]) for (q, j), x in np.ndenumerate(d) if .1 < x < cut), cell, sym


def test_volume_and_count():
    for kind, n in (('hh', 1), ('pnma', 4), ('fe2p', 3)):
        cell, sym, f = H.structure(kind, ('Ti', 'Ni', 'Si'), 39.6); assert abs(np.linalg.det(cell)) == np.float64(39.6 * n).round(6) or abs(abs(np.linalg.det(cell)) - 39.6 * n) < 1e-6
        assert len(sym) == 3 * n == len(f) and all(sym.count(e) == n for e in ('Ti', 'Ni', 'Si'))


def test_small_metal_sits_in_a_tetrahedron():
    for kind, i in (('pnma', 4), ('fe2p', 3)):
        nn, _, sym = near(kind, i, 2.6); assert sym[i] == 'Ni' and [q[1] for q in nn] == ['Si'] * 4 and 2.2 < nn[0][0]


def test_spin_input():
    c, s, f = H.structure('pnma', ('V', 'Fe', 'As'), 38.); t = H.text('t', c, s, f, (6, 8, 6), 'scf', spin=True); assert 'nspin=2' in t and 'starting_magnetization(1)=0.3' in t and ' 6 8 6 0 0 0' in t and "smearing='mv'" in t
