import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import misfit_charge as M  # noqa: E402


def test_charge_is_the_integral_of_the_profile():
    z, e = M.profile(.2, 1e-4); n = np.trapezoid(M.density(e), -z) * 1e16; assert n == pytest.approx(M.charge(.2) - M.charge(1e-4), rel=.01)


def test_parabolic_limit():
    # small hill: n ~ E^1.5, N^2 = 2 eps / (4 pi e^2) * (2/5) n(E0) E0
    E = 1e-4; assert M.charge(E) == pytest.approx(1e16 * np.sqrt(2 * M.EPS / (4 * np.pi * M.E2) * .4 * M.density(E) * E), rel=1e-3)


def test_more_charge_blocks_more():
    p = [M.odds(N, 37.)[0] for N in (1e11, 1e12, 1e13)]; assert p[0] > p[1] > p[2]; assert M.crossings(.116) == pytest.approx(9.1e12, rel=.02)
