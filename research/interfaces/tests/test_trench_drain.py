import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import trench_drain as D  # noqa: E402


def test_random_walk_gives_the_diffusion_time():
    rng = np.random.default_rng(1); L = 40; x = np.zeros(4000); t = np.zeros(4000); on = np.ones(4000, bool)              # closed end at 0, exit at L steps of 1; D = 1/2
    while on.any():
        x[on] = abs(x[on] + rng.choice((-1., 1.), on.sum())); t[on] += 1; on = x < L
    assert t.mean() == pytest.approx(L ** 2, rel=.05)                                                                  # = L^2 / (2 D)


def test_rib_far_from_the_foot_and_field_far_below():
    N, w = 5e14, 1.5; z, x, U = D.solve(N, w, 2., .5, 1e3); assert U[0, 0] == pytest.approx(-D.QEPS * N * (w * 1e-4) ** 2 / 8, rel=.01)
    low = U[z > 6]; assert np.ptp(low, 1).max() < 1e-4 and np.polyfit(z[z > 6], low[:, 0], 1)[0] == pytest.approx(-.1, rel=.01)      # 1 kV/cm = 0.1 eV per um


def test_flat_rib_is_pure_diffusion_and_a_hill_slows():
    z = np.arange(0, 1001) * .05; U = np.zeros((1001, 5)); T, N = 60, 0.; assert D.drain(z, U, T, 0, N)[1] == pytest.approx(D.plain(T, 50, 1)[0], rel=.01)
    V = U.copy(); V[600:640] = .05; a, b = D.drain(z, V, T, 0, N); assert a == pytest.approx(.05) and b > 100 * D.plain(T, 50, 1)[0]


def test_loss_in_plain_ribs():
    assert D.survive(1) == pytest.approx(.88) and D.survive(D.plain(55, 50, 1.5)[1]) < 1e-6 and D.push() < D.KB * 50
