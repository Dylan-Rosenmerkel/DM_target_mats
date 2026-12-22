import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import contact as B                                           # noqa: E402
import device as D                                            # noqa: E402


def test_sheet_is_the_depletion_layer():
    """Far inside the sheet the field is the textbook depletion field, and the field equals the charge in front of it (Gauss)."""
    x, F, n0 = B.sheet(1e16, 1e13, 14.5)
    assert abs(F[-1] / np.sqrt(2 * D.Q * 1e16 * 1.1 / D.EPS) - 1) < 0.01
    q = 1e16 - n0 - 1e13
    G = F[0] + D.Q / D.EPS * np.concatenate([[0], np.cumsum(0.5 * (q[1:] + q[:-1]) * np.diff(x))])
    k = F > 500
    assert np.abs(G[k] / F[k] - 1).max() < 0.02


def test_holes_are_conserved_and_field_rises():
    x, F, n0 = B.sheet(1e16, 1e13, 14.5)
    c, n, F1 = B.emit(0.045, 5.0, x, F, n0, 1000.0, np.geomspace(1e-9, 1e5, 300))
    assert abs(np.sum((n0 - n) * np.gradient(x)) * D.PIX / c[-1] - 1) < 1e-6
    assert (np.diff(c) >= 0).all() and (F1 >= F).all()


def test_grid_and_time_step_converged():
    a = B.exposure_dark(0.045, 1e16, 1e13, 5.0, 14.5, 1000.0)
    b = B.exposure_dark(0.045, 1e16, 1e13, 5.0, 14.5, 1000.0, n=12000, nt=1200)
    assert abs(a / b - 1) < 0.1
