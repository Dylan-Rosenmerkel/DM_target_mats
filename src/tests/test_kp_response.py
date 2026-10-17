import numpy as np
from dmtargets import kp_response as K, dielectric as D


def test_bhz_reduces_to_massive_dirac():
    """With B = D = 0 the 4-band model is a massive Dirac cone: Im eps must match the analytic g=2 result."""
    A, M = 0.9, 0.0225
    v = A / K.HBARC
    model = K.BHZ3D(0, M, A, A, 0, 0)
    k, dV = K.kgrid_ball(0.12, 70)
    w = np.linspace(0.001, 0.2, 200)
    im = K.im_eps(model, np.array([0.02, 0, 0]), w, k, dV, sigma=0.002)
    ref = D.dirac_eps_aniso(np.array([[0.02 * K.HBARC, 0, 0]]), w, [v] * 3, M, [1] * 3, g=2, Lam=1e4).imag.ravel()
    j = slice(80, 180)
    assert np.allclose(im[j], ref[j], rtol=0.03)
    assert np.all(im[w < 2 * M - 0.01] < 1e-3 * ref.max())     # nothing below the gap


def test_bands_inverted_ring():
    """M B > 0 and A^2 < 2 M B gives a ring of minimum gap at k0^2 = (2 M B - A^2) / (2 B^2)."""
    M, B, A = 0.05, 20.0, 0.5
    model = K.BHZ3D(0, M, A, A, B, B)
    kk = np.array([[x, 0, 0] for x in np.linspace(0, 0.1, 2001)])
    E = model.bands(kk)[0]
    k0 = kk[np.argmin(E[:, 2] - E[:, 1]), 0]
    assert abs(k0 - np.sqrt((2 * M * B - A**2) / (2 * B**2))) < 2e-4


def test_kk_real_static_limit():
    """Kramers-Kronig of a narrow absorption line at w0 gives Re eps(0) - 1 = (2/pi) * area / w0."""
    w = np.linspace(1e-4, 1.0, 4000)
    w0, s = 0.4, 0.01
    im = np.exp(-0.5 * ((w - w0) / s) ** 2)
    area = np.trapezoid(im, w)
    assert abs(K.kk_real(w, im)[0] - 2 / np.pi * area / w0) < 0.01 * (2 / np.pi * area / w0)


def test_dielectric_kk_no_roundoff_spikes():
    """Regression: dielectric.kk_real_from_imag skipped the singular point via d == 0, which failed under rounding."""
    w = np.linspace(0, 3, 6000)
    im = np.exp(-0.5 * ((w - 1.0) / 0.1) ** 2)
    re = D.kk_real_from_imag(w, im)
    assert np.all(np.isfinite(re)) and np.max(np.abs(re)) < 10
