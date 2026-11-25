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


def test_coulomb_weighting_keeps_threshold_and_loss_table_shape():
    from dmtargets.ii_kspace import loss_table
    k2 = _grid(20)
    recip = 2 * np.pi * np.eye(3) / 5.0                     # cubic, a = 5 A
    ps = phase_space((32.0 * k2)[..., None], (32.0 * k2)[..., None], de=0.05, emax=3.0, recip=recip, q0=0.5)
    s = suppression(ps, Eg=1.0, Emax=3.0, smooth=0.1)
    th = threshold(s['E'], s['r_e'], 0.02)
    assert 1.2 < th < 1.7                                    # momentum conservation, not the matrix element, sets the threshold
    E1, wg, cdf = loss_table(ps, Eg=1.0, e1_max=1.5)
    c = cdf[0]
    J = len(E1) - 1
    assert c[J, J] > 0 and np.all(np.diff(c[J, :J + 1]) >= -1e-12)   # a valid cdf at the top energy
    # energy conservation: the pair cannot take more than E1 (w <= E1 + Eg - Eg)
    assert wg[J] <= E1[J] + 1e-9


def test_vertical_split_conserves_energy():
    from dmtargets.first_pair import QSplit
    N = 12
    k2 = _grid(N)
    E = np.concatenate([(-2.0 * k2)[..., None], (1.0 + 32.0 * k2)[..., None]], axis=3)   # one valence, one conduction band, gap 1
    qs = QSplit(E, nval=1, Eg=1.0, mode='vertical', seed=1)
    ee, eh = qs(np.array([0.5, 1.0, 1.5]))
    assert np.allclose(ee + eh, [0.5, 1.0, 1.5])
    assert np.all(ee >= 0) and np.all(eh >= 0)
    assert np.all(ee > eh)                                   # vertical: the steeper (conduction) band takes most of the excess
