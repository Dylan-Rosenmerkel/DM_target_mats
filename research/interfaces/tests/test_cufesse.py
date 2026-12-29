import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import cufes2 as C  # noqa: E402
import cufesse as X  # noqa: E402


def bonds(cell, sym, frac):
    out = []
    for i in range(len(sym)):
        d = np.array(frac)[:, None] - np.array(frac)[None]; d = d[i] - np.round(d[i]); r = np.linalg.norm(d @ cell, axis=1); r[i] = 9
        out.append(sorted(sym[j].rstrip('12') for j in np.argsort(r)[:4]))
    return out


@pytest.mark.parametrize('x', (0, .25, .5))
def test_bulk_cells(x):
    cell, sym, frac = X.bulk(x, 5.35, X.H_OWN); assert len(sym) == 16 and sym.count('Se') == 8 * x and sym.count('Fe1') == sym.count('Fe2') == 2 and sym.count('Cu') == 4
    assert cell[0, 0] == pytest.approx(5.35) and cell[2, 2] == pytest.approx(5.35 * C.C_OWN / C.A_OWN)
    for s, b in zip(sym, bonds(cell, sym, frac)):                   # chalcopyrite: every anion has two Cu and two Fe
        assert b == ['Cu', 'Cu', 'Fe', 'Fe'] if s in C.ANION else set(b) <= {'S', 'Se'}


def test_stack():
    cell, sym, frac, plane = X.stack(.92, .98); assert len(sym) == 32 and sym.count('Se') == 4 and sym.count('Cu') == 8 and sym.count('Fe1') == sym.count('Fe2')
    assert cell[2, 2] == pytest.approx(C.A_SI / 2 * (3 * .92 + 3 * .98 + 2 * .95)); se = [p for s, p in zip(sym, plane) if s == 'Se']; assert min(se) == 3.5 and max(se) == 6.5
    for s, b in zip(sym, bonds(cell, sym, frac)):
        assert b == ['Cu', 'Cu', 'Fe', 'Fe'] if s in C.ANION else set(b) <= {'S', 'Se'}


def test_optics_input():
    a, b = X.optics_inputs(.5, 1.03, np.zeros((16, 3)), 2.); assert "nbnd=170, nosym=.true., noinv=.true." in a and " 5 5 3 0 0 0" in a and "calculation='nscf'" in a and "prefix='optics'" in b


def test_step_recovers_known_shift():
    _, sym, _, plane = X.stack(.92, .98); v = {'Cu': -1., 'Fe': -2., 'S': -3., 'Se': -4.}; k = X.kinds(sym)
    V = [v[e] + (.2 if p > 3.5 else 0) for e, p in zip(k, plane)]; A, B = dict(Ev=5., V=v), dict(Ev=5.1, V=v)
    assert all(d == pytest.approx(.3) for d in X.step(dict(plane=plane, sym=sym, V=V), A, B).values())
