import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
R = None
try:
    import cufes2_reach as R  # noqa: E402
except (FileNotFoundError, OSError):                             # limit data of AxionLimits not installed
    pass
pytestmark = pytest.mark.skipif(R is None, reason='AxionLimits data missing')


def test_film_like_silicon_absorbs_the_same_either_way():
    e = np.array([R.Q.M.EPS_SI + 1e-3j]); a, b = (R.strength(np.array([1.]), e, 1., t) for t in (False, True)); assert a == pytest.approx(b, rel=1e-3) and a > 0


def test_thin_film_wins_when_it_screens_more():
    e = np.array([30 + 1j]); assert R.strength(np.array([1.]), e, 1., True) > 3 * R.strength(np.array([1.]), e, 1.)


def test_no_absorption_below_the_gap():
    e = R.eps(np.array([.5, .7])); assert e[0].imag == 0 and e[1].imag > 0
    assert R.sigma3(R.loss_inas, .1, 'light', .415, 5.67, 5.) == np.inf
