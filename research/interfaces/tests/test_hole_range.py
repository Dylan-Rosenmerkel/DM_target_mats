import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import hole_range as R  # noqa: E402


def test_weak_screened_coulomb_is_born():
    k, m, lam, eps = .1, .01, 20., 200.; g = R.E2 / eps * m / R.H2M; b = 4 * (k * lam) ** 2
    born = 2 * np.pi * g ** 2 / (4 * k ** 4) * (np.log(1 + b) - b / (1 + b)); assert R.transport_section(k, m, lam, eps=eps) == pytest.approx(born, rel=.03)


def test_strong_repulsion_stays_below_born():
    k, m, lam = .036, .78, 16.; g = R.E2 / R.EPS * m / R.H2M; b = 4 * (k * lam) ** 2
    born = 2 * np.pi * g ** 2 / (4 * k ** 4) * (np.log(1 + b) - b / (1 + b)); s = R.transport_section(k, m, lam); assert 0 < s < .6 * born


def test_sound_mobility_formula():
    # closed form 2 sqrt(2 pi) e hbar^4 C / (3 m^5/2 (kT)^3/2 E1^2)
    m, T = 1., 100.; hb, me, q = 1.0545718e-34, 9.10938e-31, 1.602177e-19; x = np.linspace(1e-4, 30, 200001); w = x ** 1.5 * np.exp(-x)
    mu = 1.75882e15 * np.sum(w / R.rate_sound(x * R.KB * T, m, T)) / np.sum(w)
    assert mu == pytest.approx(1e4 * 2 * np.sqrt(2 * np.pi) * q * hb ** 4 * R.C11 / (3 * me ** 2.5 * (1.380649e-23 * T) ** 1.5 * (R.E1 * q) ** 2), rel=.01)
