import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scripts'))
import doped_spacer as D  # noqa: E402


def test_sheet():
    """Plate capacitor: V = e N d / (eps0 eps)."""
    assert D.sheet(.31, 10.) == pytest.approx(.31 * 8.8542e-14 * 11.1 / (1.60218e-19 * 10e-8), rel=1e-3)


def test_transmission(monkeypatch):
    monkeypatch.setattr(D, 'EV_GAP', -.3); monkeypatch.setattr(D, 'FILM_GAP', .3)          # V = 0: square barrier 0.3 eV, same edge on both sides
    e, d, m = .05, 10., D.MH; k = np.sqrt((.3 - e) * m / D.H2M)
    assert D.transmission(e, d, 0., m) == pytest.approx(1 / (1 + (.3 * np.sinh(k * d)) ** 2 / (4 * e * (.3 - e))), rel=1e-6)
    monkeypatch.undo(); assert 0 < D.transmission(.01, 20., .31) < D.transmission(.01, 10., .31) < 1


def test_roughness_monte_carlo():
    """Formula against ions thrown at random into a periodic box (wavelengths up to the box)."""
    rng = np.random.default_rng(1); L, n, N, d, z = 1000., 128, 5e12, 20., 5.; q1 = 2 * np.pi * np.fft.fftfreq(n, L / n); q = np.hypot(*np.meshgrid(q1, q1)); q[0, 0] = 1; var = []
    for _ in range(40):
        t = [np.histogram2d(*rng.uniform(0, L, (2, rng.poisson(N * 1e-16 * L * L))), bins=n, range=[[0, L]] * 2)[0] for _ in range(2)]
        v = 2 * np.pi * D.E2 / q * np.exp(-(q * D.S) ** 2 / 2) * (np.fft.fft2(t[0]) * np.exp(-q * z) - np.fft.fft2(t[1]) * np.exp(-q * (z + d))); v[0, 0] = 0
        var.append((np.abs(np.fft.ifft2(v)) ** 2).mean() / (L / n) ** 4)
    assert np.sqrt(np.mean(var)) == pytest.approx(D.roughness(N, d, z, lmax=L), rel=.15)
