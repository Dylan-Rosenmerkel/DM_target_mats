import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import misplaced as M  # noqa: E402

C = M.C


def neighbours(case):
    c, sym, frac, _ = M.cell(case); r = np.array(frac) @ np.array(c); s = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) @ np.array(c); out = []
    for a in r:
        d = np.linalg.norm(r[None] + s[:, None] - a, axis=2); out.append([sym[j] for j in np.argwhere((d > .1) & (d < 2.8))[:, 1]])
    return sym, out


@pytest.mark.parametrize('case', M.CASES)
def test_same_atoms_and_fourfold(case):
    sym, nn = neighbours(case); assert sorted(sym) == sorted(M.cell('ideal')[1]) and (sym.count('Al'), sym.count('P')) == (2, 2) and all(len(x) == 4 for x in nn)
    touch = [x.count('Al') for s, x in zip(sym, nn) if s == 'P']; assert touch == ([1, 1] if case in ('ideal', 'swapped') else [0, 0])


def test_moved_the_right_way():
    z = {k: dict(zip(('P', 'Al'), ([round(f[2] * 16) for f, s in zip(M.cell(k)[2], M.cell(k)[1]) if s == e] for e in ('P', 'Al')))) for k in M.CASES}
    assert z['ideal']['Al'] == [7, 15] and z['ideal']['P'] == [8, 14] and z['P_up']['P'] == [9, 13] and sorted(z['Al_down']['Al']) == [0, 6] and z['swapped']['P'] == [7, 15]
