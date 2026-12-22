import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import qwell as Q                                            # noqa: E402

Z = Q.grid()
OM = np.linspace(0.05, 3.0, 1500)


def test_undoped_level_and_sum_rule():
    r = Q.doped(0.115, 2 * Q.D_ML, 1.0, Z)
    assert abs(r['level'] - 0.115) < 1e-4
    y, f = Q.dipole(Z, r['U'], OM)
    assert abs(f - 1) < 0.02 and abs(np.trapezoid(y, OM) - 1) < 0.03


def test_delta_well_photoionisation():
    """Closed form for a zero-range well: |<k|z|0>|^2 = (k0/pi) (4 k0 k/(k0^2 + k^2)^2)^2, odd states sin(kz)/sqrt(pi)."""
    w = 0.6
    y, _ = Q.dipole(Z, Q.depth(0.1, w, Z) * Q.box(Z, w), OM)
    k0, k = np.sqrt(Q.MZ * 0.1 / Q.H2M), np.sqrt(Q.MZ * np.clip(OM - 0.1, 0, None) / Q.H2M)
    a = (Q.MZ / Q.H2M) ** 2 * OM * (k0 / np.pi) * (4 * k0 / (k0**2 + k**2) ** 2) ** 2 * k / 2
    m = (OM > 0.12) & (OM < 0.8)
    assert np.abs(y[m] / a[m] - 1).max() < 0.1


def test_neutral_layer_and_exchange_limit():
    """No Hartree potential far away from a neutral layer; exchange at the Fermi level of a thin layer is 2 e^2 kF/(pi eps)."""
    r = Q.doped(0.115, 2 * Q.D_ML, 5e12, Z)
    assert abs(r["U"][-1]) < 1e-3 and r['level'] > 0.115
    rho = Q.box(Z, 4.0) / 4.0
    kF = np.sqrt(2 * np.pi * 1e10 * 1e-16)
    assert abs(Q.exchange_kF(1e10, rho, Z) / (2 * Q.E2 * kF / np.pi) - 1) < 0.05
