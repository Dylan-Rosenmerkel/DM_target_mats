import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import si_lattice_screen as S  # noqa: E402

VAL = dict(Sc=3, Ti=4, V=5, Nb=5, Cr=6, Mn=7, Fe=8, Co=9, Ni=10, Si=4, Ge=4, P=5, As=5, S=6)


def shells(name):
    cell, sym, f, _ = S.structure(name); r = f @ cell; sh = np.array([(i, j, k) for i in (-2, -1, 0, 1, 2) for j in (-2, -1, 0, 1, 2) for k in (-2, -1, 0, 1, 2)]) @ cell; out = []
    for a in r:
        d = np.linalg.norm(r[None] + sh[:, None] - a, axis=2); out.append(sorted((round(float(x), 2), sym[j]) for (i, j), x in np.ndenumerate(d) if .1 < x < 2.7))
    return sym, out


@pytest.mark.parametrize('name', S.LIST)
def test_electron_count(name):
    kind = S.LIST[name][0]; _, sym, _, _ = S.structure(name); n = sum(VAL[s] for s in sym); assert n == {'hh': 18, 'pyrite': 80, 'skutterudite': 96}[kind]


def test_pyrite_pairs_are_mixed():
    sym, nn = shells('CoPS')
    for s, x in zip(sym, nn):
        e = [q[1] for q in x]
        assert (s == 'Co' and sorted(e) == ['P'] * 3 + ['S'] * 3) or (s == 'P' and x[0][1] == 'S' and x[0][0] < 2.3 and e.count('Co') == 3) or (s == 'S' and x[0][1] == 'P' and e.count('Co') == 3)


def test_skutterudite_and_half_heusler():
    sym, nn = shells('CoP3'); assert all([q[1] for q in x] == ['P'] * 6 for s, x in zip(sym, nn) if s == 'Co') and all(sorted(q[1] for q in x) == ['Co', 'Co', 'P', 'P'] for s, x in zip(sym, nn) if s == 'P')
    sym, nn = shells('VCoSi'); assert sorted(q[1] for q in nn[1]) == ['Si'] * 4 + ['V'] * 4 and [q[1] for q in nn[0]] == ['Co'] * 4
