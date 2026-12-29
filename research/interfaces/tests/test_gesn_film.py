import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import gesn_film as G  # noqa: E402


def test_filling_and_edge():
    assert G.filling(1e18) == pytest.approx(.1033, abs=.003) and G.filling(1e18) / G.filling(1e17) == pytest.approx(10 ** (2 / 3))
    w = np.array([.45, .51, .6, .8]); e = G.eps(w, n=1e17); a = e.imag * w / G.N0 / G.Q.C.hbarc_eVcm; assert (a[:2] == 0).all() and a[2] == pytest.approx(1.9e4 * .1 ** .5 / .6)


def test_film_budget_is_left_alone():
    old = G.B.ni(50.); G.with_gesn(G.B.t_max, G.B.depleted, 1e-4, 1e-9, G.GAP); assert G.B.ni(50.) == old and G.with_gesn(G.B.depleted, 50., 1e-4, 1e-9, G.GAP) == pytest.approx(G.B.depleted(50., 1e-4, 1e-9, G.GAP) * (G.ME * G.MH / G.B.MC / G.B.MV) ** .75)
