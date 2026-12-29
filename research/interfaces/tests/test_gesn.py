import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import gesn as G  # noqa: E402


def neighbours(cell, frac):
    """The nearest distances of every atom, periodic copies included."""
    f = np.array(frac); s = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    d = np.linalg.norm((f[:, None, None] - f[None, :, None] + s[None, None]) @ cell, axis=-1).reshape(len(f), -1); d[d < 1e-6] = 99; return np.sort(d, axis=1)


@pytest.mark.parametrize('tin', (False, True))
def test_bulk_is_diamond(tin):
    cell, sym, f = G.bulk(tin, 5.7); d = neighbours(cell, f); assert np.allclose(d[:, :4], 5.7 * 3 ** .5 / 4) and (d[:, 4] > 3.9).all() and sym.count('Sn') == tin and len(sym) == 8


def test_superlattice():
    cell, sym, f, p = G.superlattice(5.7); d = neighbours(cell, f); assert len(sym) == 32 and sym.count('Sn') == 2 and d[:, 3].max() < 2.55 and d[:, 0].min() > 2.4 and d[:, 4].min() > 3.8
    r = np.array(f)[[i for i, s in enumerate(sym) if s == 'Sn']] @ cell; assert np.allclose(abs(r[0] - r[1])[:2], cell[0, 0] / 2)      # same order as in the bulk cell
    a, b = G.traces(cell, f, p, 5.7); e = (G.RATIO - 1) / 2; assert a == pytest.approx(2 * e * (1 - G.C12_C11), rel=.05) and b == pytest.approx(-2 * e * (1 - G.C12_C11), rel=.05)


def test_line_up_recovers_known_step():
    _, sym, _, p = G.superlattice(5.7); v = {'Ge': -3., 'Sn': -5.}; V = [v[s] + .1 * (q > 7) for s, q in zip(sym, p)]
    r = dict(sl=dict(plane=p, sym=sym, V=V), Ge=dict(Ev=1., V={'Ge': -3.}), GeSn=dict(Ev=1.2, V=v), tr=[.01, -.01]); o = G.line_up(r, 2.)
    assert o['pbe'] == pytest.approx(.1 + .2 + .04) and o['at_sn'] == pytest.approx(o['pbe'])


def test_equal_vectors_same_crystal():
    cell, sym, f = G.bulk(True, 5.8); c2, f2 = G.equal(cell, f); assert np.allclose(np.linalg.norm(c2, axis=1), 5.8 * 1.5 ** .5) and np.linalg.det(c2) == pytest.approx(np.linalg.det(cell))
    d = (f2 @ c2 - f @ cell) @ np.linalg.inv(cell); assert np.allclose(d, np.round(d))
