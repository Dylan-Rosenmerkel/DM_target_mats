import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import dark_model as K                                       # noqa: E402
import model as M                                            # noqa: E402


def test_fermi_level_zero_temperature():
    """Weak compensation, T -> 0: mu = 0.61 e^2/(eps r_s), r_s = (3/(4 pi N_A))^(1/3) (Shklovskii & Efros), i.e. 0.98 e^2 N_A^(1/3)/eps."""
    _, _, mu = K.tail(1e16, 0.5, n=20000)
    assert abs(mu / (K.VC * (4 * np.pi * 1e16 / 3) ** (1 / 3)) - 0.61) < 0.03


def test_neutrality_and_empty_weak_sites():
    """One hole missing per donor, and no neutral acceptor far above mu at low temperature."""
    sh, wt, mu = K.tail(1e16, 4.0, n=15000)
    assert abs(wt.sum() - 7) < 0.02                          # 8 neighbours, one ionised
    assert wt[sh > mu + 0.006].sum() < 1e-6


def test_one_shot():
    """The integral of the transient cannot exceed the number of weak holes."""
    e, h = np.array([0.02]), np.array([1e-6])
    n = 1e13 * K.D.PIX * M.T_UM * 1e-4 * 1e-6
    t = np.concatenate([[0], np.geomspace(1e-6, 1e6, 4000)])
    assert abs(np.trapezoid(K.tail_dark(0.045, 1e13, 6.0, t, e, h), t) / n - 1) < 0.02


def test_field_tunnelling_scale():
    assert K.tunnel_rate(0.045, 1e3) < 1e-60 < 1e-3 < K.tunnel_rate(0.045, 1e4)
