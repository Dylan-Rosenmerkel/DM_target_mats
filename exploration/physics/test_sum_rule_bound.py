"""The bound of sum_rule_bound.py against an independent solution of the same linear program.

python -m pytest exploration/physics
"""

import math

import numpy as np
import pytest
import sum_rule_bound as B
from scipy.optimize import linprog


@pytest.mark.parametrize(
    ('m', 'gap', 'wp'), [(1e5, 0.2, 16.6), (1e6, 1.1, 16.6), (1e7, 0.05, 30.0), (1e8, 1.1, 5.0)]
)
def test_dual_agrees_with_the_primal_program(m, gap, wp):
    """Largest sum of x eta over all x = W dw >= 0 with sum x/w <= pi/2 and sum x w <= pi/2 wp^2."""
    q = B.momentum_grid(m, gap)[20:-1:40]
    dual = B.best_response(m, q, gap, wp, nw=500, na=2000)
    for k, d in zip(q, dual):
        top = k * B.VMAX - k * k / (2 * m)
        w = gap * (top / gap) ** np.linspace(0, 1, 500)
        e = B.eta(w / k + k / (2 * m))
        size = e.max()
        s = linprog(
            -e / size,
            A_ub=[1 / w, w / wp**2],
            b_ub=[math.pi / 2, math.pi / 2],
            bounds=(0, None),
            method='highs',
        )
        assert s.status == 0
        assert -s.fun * size <= d * (1 + 1e-9)  # weak duality: the bound is never below the true maximum
        assert d == pytest.approx(-s.fun * size, rel=2e-3)


def test_computed_loss_functions_respect_the_bound():
    packages = [p['id'] for p in B.dm.packages()]
    for name, (key, electrons, mass) in B.MATERIALS.items():
        r = B.dm.load(next(i for i in packages if key in i))
        volume = mass * 1.66053907 / r['density']
        wp = B.plasma_energy(electrons, volume)
        q = np.array([200.0, 2000.0, 8000.0])
        w = np.linspace(1e-3, r['w0'][-1], 4000)
        for k in q:
            W = r['W'](np.full(len(w), k), w)
            assert (W >= 0).all(), name
            assert np.trapezoid(W / w, w) <= math.pi / 2 * 1.001, name
            assert np.trapezoid(W * w, w) <= math.pi / 2 * wp**2 * 1.02, name
