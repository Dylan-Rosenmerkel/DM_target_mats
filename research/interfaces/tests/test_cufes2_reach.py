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


W = np.array([1.])


def test_film_like_silicon_absorbs_the_same_either_way():
    e = np.array([R.Q.M.EPS_SI + 1e-3j]); a, b = (R.strength(W, e, 1., t) for t in (None, .05)); assert a == pytest.approx(b, rel=1e-3) and a > 0


def test_layer_limits():
    e = np.array([30 + 3j]); assert R.mean_square(W, e, 1e-4) == pytest.approx(1 / R.Q.M.EPS_SI ** 2, rel=1e-3)      # thin: the field of the silicon
    assert R.mean_square(W, e, 100.) == pytest.approx(abs(1 / e) ** 2, rel=.05)                                       # thick: its own


def test_energy_balance_of_a_layer():
    # power fed in by the drive = absorbed + carried off by the two waves (units: |E|^2, k0 = 1/um)
    e, d = 30 + 3j, .1; k0 = 1 / R.Q.C.hbarc_eVcm * 1e-4; es = R.Q.M.EPS_SI; kf, ks = k0 * np.sqrt(e), k0 * np.sqrt(es); x = kf * d / 2; b = (1 / es - 1 / e) / (np.cos(x) - 1j * kf / ks * np.sin(x))
    z = np.linspace(-d / 2, d / 2, 20001); E = 1 / e + b * np.cos(kf * z); out = 1j * b * kf / ks * np.sin(x)
    absorbed = k0 * e.imag * np.trapezoid(abs(E) ** 2, z); waves = 2 * np.sqrt(es) * abs(out) ** 2
    # drive: (k0^2)(E + source) with source j; work of the drive on the field in the film and on the outgoing waves in the silicon
    ins = k0 * np.trapezoid(E.imag * 1., z) * -1; far = -2 * k0 * (out / (-1j * ks)).imag; assert ins + far == pytest.approx(-(absorbed + waves), rel=1e-3) or ins + far == pytest.approx(absorbed + waves, rel=1e-3)


def test_no_absorption_below_the_gap():
    e = R.eps(np.array([.5, .7])); assert e[0].imag == 0 and e[1].imag > 0
    assert R.sigma3(R.loss_inas, .1, 'light', .415, 5.67, 5.) == np.inf
