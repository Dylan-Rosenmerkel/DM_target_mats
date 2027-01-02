import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import surface_float as S  # noqa: E402


@pytest.mark.parametrize('pair', (('Al', 'P'), ('B', 'P')))
@pytest.mark.parametrize('n', (1, 3))
@pytest.mark.parametrize('case', S.CASES)
def test_slab(case, n, pair):
    cell, sym, r, free = S.slab(case, n, pair); N = 2 * (S.NSI + 2 + n); assert len(sym) == N + 4 and sorted(sym) == sorted(['H'] * 4 + ['Si'] * (2 * S.NSI + 1) + list(pair) + ['Ge'] * (2 * n + 1))
    nn = []
    for i in range(N):
        d = [np.linalg.norm(r[j] + (a * cell[0, 0], b * cell[1, 1], 0) - r[i]) for j in range(len(sym)) for a in (-1, 0, 1) for b in (-1, 0, 1)]; nn.append(sum(.1 < x < 2.62 for x in d))
    assert nn[:N - 2] == [4] * (N - 2) and nn[N - 2:] == [3, 3]                # every atom has four bonds, the dimer atoms three
    assert sum(free) == N - 4 and np.linalg.norm(r[N - 2] - r[N - 1] + np.array([cell[0, 0], 0, 0]) * round((r[N - 1] - r[N - 2])[0] / cell[0, 0])) == pytest.approx(2.55, abs=.1)
    assert r[:, 2].min() == pytest.approx(1.5) and cell[2, 2] - r[:, 2].max() == pytest.approx(S.VAC)
