import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import device as D                                       # noqa: E402
import model as M                                        # noqa: E402


def test_barrier_against_poisson():
    """Warm, closed state: the 1D Poisson barrier with real acceptor statistics agrees with the depletion formula within a few kT."""
    d = D.D_for_barrier(0.6, 1e13, 30.0)
    x, V = D.poisson(100.0, 0.0, d, 1e13, 30.0, 0.156, 1e17, 1e13, L_um=20)
    assert abs((V[x <= 30].max() - V[-1]) - 0.6) < 0.03
    assert abs(float(D.barrier(d, 1e13, 30.0)) - 0.6) < 1e-9


def test_frozen_sheet_bookkeeping():
    """The bias that gives F = F0 in the target makes the field at the target edge of the n layer vanish; closed state gives F = 0."""
    N, W, phi = 1e13, 30.0, 0.25
    F0, Vp = D.frozen_field(phi, N), D.v_punch(N, W)
    assert abs(F0 - (Vp - D.D_for_barrier(phi, N, W)) / (W * 1e-4)) < 1e-6 * F0
    assert abs(D.target_field(D.back_bias(F0, F0, N, W), F0, N, W) - F0) < 1e-6 * F0
    assert abs(D.target_field(D.D_for_barrier(phi, N, W), F0, N, W)) < 1e-6 * F0


def test_leakage():
    phi = D.barrier_needed(100.0, 1e-7, 86400.0)
    assert abs(D.leakage_pix_s(phi, 100.0) * 86400.0 / 1e-7 - 1) < 1e-6


def test_miri_calibration():
    """Both MIRI arrays are reproduced by the fit; thermal emission is far too small to explain them."""
    for r in D.MIRI:
        got = D.hopping_dark_pix_day(0.0537, r['N'], 'fit', t_um=r['t']) / 86400 / D.PIX * (25e-4) ** 2
        assert abs(got / r['dark'] - 1) < 1e-6
    r = D.MIRI[0]
    assert r['N'] * (25e-4) ** 2 * r['t'] * 1e-4 * M.emission_rate(0.0537, 6.7, 700.0) < 1e-10 * r['dark']


def test_on_off_statistics():
    """Toy Monte Carlo of the ON - OFF counting: 1.64 sigma."""
    rng = np.random.default_rng(1)
    B = D.background(365.25 / 2, 365.25 / 14)
    diff = rng.poisson(B, 20000) - rng.poisson(B, 20000)
    assert abs(D.signal_needed_onoff(365.25) / np.quantile(diff, 0.95) - 1) < 0.04
