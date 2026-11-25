"""Momentum-conserving impact-ionization phase space: parabolic bands reproduce the analytic threshold E_th = E_g (1 + 2 mu)/(1 + mu)
(mu = m_e/m_h; electron-initiated, kinetic energy above the CBM), within the grid resolution."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from dmtargets.ii_kspace import phase_space, suppression, threshold, rate_factor


def _grid(N):
    i = np.fft.fftfreq(N) * N
    kx, ky, kz = np.meshgrid(i, i, i, indexing='ij')
    return (kx ** 2 + ky ** 2 + kz ** 2) / N ** 2


def test_parabolic_threshold_equal_masses():
    k2 = _grid(28)
    ps = phase_space((32.0 * k2)[..., None], (32.0 * k2)[..., None], de=0.04, emax=3.0)
    s = suppression(ps, Eg=1.0, Emax=3.0, smooth=0.08)
    th = threshold(s['E'], s['r_e'], 0.02)
    assert 1.3 < th < 1.6                     # analytic 1.5
    assert np.all(s['r_e'][s['E'] < 1.25] < 1e-6)
    f = rate_factor(s)[0][1]
    assert f.max() <= 1.0 and f[s['E'] < 1.25].max() < 1e-6


def test_light_electron_lowers_threshold():
    k2 = _grid(28)
    ps = phase_space((32.0 * k2)[..., None], (16.0 * k2)[..., None], de=0.04, emax=3.0)   # m_e/m_h = 0.5
    s = suppression(ps, Eg=1.0, Emax=3.0, smooth=0.08)
    th = threshold(s['E'], s['r_e'], 0.02)
    assert 1.15 < th < 1.45                   # analytic 1.33
