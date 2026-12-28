import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import film_budget as B  # noqa: E402


def test_silicon_carrier_density(monkeypatch):
    monkeypatch.setattr(B, 'MC', 1.08); monkeypatch.setattr(B, 'MV', 1.1)
    assert 4e9 < B.ni(300, 1.12) < 2e10


def test_activation_energies():
    slope = lambda f, *a: -np.log(f(61, *a) / f(60, *a)) / (1 / 61 - 1 / 60) * B.KB
    assert slope(B.depleted, 1e-4, 1e-9) == pytest.approx(B.GAP / 2, abs=.01)
    assert slope(lambda T: B.ni(T) ** 2) == pytest.approx(B.GAP, abs=.02)


def test_collection_and_limits():
    assert B.collected(1e-6, 60, 1e-8) > .99 and B.collected(1e-3, 60, 1e-10) == pytest.approx(B.length(60, 1e-10) / 1e-3, rel=1e-3)
    T = B.t_max(B.depleted, 1e-4, 1e-9); assert B.depleted(T, 1e-4, 1e-9) == pytest.approx(B.GOAL, rel=1e-6) and B.t_max(B.ntype, 1e-4, 1e-9, 1e18) > T


def test_trench():
    v, a = B.trench(1e-5, 5e-3, 2e-4); assert v == pytest.approx(5e-4) and a == pytest.approx(50)
