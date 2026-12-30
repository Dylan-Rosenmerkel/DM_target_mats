"""DeviceCascade with the surface off and no doping must reproduce the bulk CascadeELF (same physics), and the Lindhard free-carrier
rate must be positive and grow with density. Skipped when the first-principles inputs (EPW tables, band tables) are not present."""
import os, sys
import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), os.path.join(ROOT, 'src', 'analysis')]


def _setup():
    try:
        from si_cascade_setup import Setup
        return Setup(first='vertical')
    except Exception as e:                                   # missing EPW / band tables on this machine
        pytest.skip(f'first-principles inputs unavailable: {e}')


def test_no_surface_equals_bulk():
    S = _setup()
    from dmtargets.device_cascade import DeviceCascade, load_tables
    vt, _ = load_tables(ROOT)
    n = 4000
    for hw in (5.65, 7.76):
        a = S.build(163.0, variant='band', seed=1); b = S.build(163.0, variant='band', seed=2)
        nb = a.pairs(hw, n)
        ne, dg = DeviceCascade(b, vt, dict(E_eV=[3, 8], d_nm=[5, 5]), surface=False, bandpass_nm=0.0, D_x_nm=0.0,
                               seed=3).photons(hw, n, return_diag=True)
        assert np.array_equal(ne, dg['pairs'])               # every created electron is extracted in the bulk
        pb, pd = np.mean(nb == 2), np.mean(dg['pairs'] == 2)
        assert abs(pb - pd) < 4 * np.sqrt(2 * pb * (1 - pb) / n) + 1e-3


def test_free_carrier_rate_monotone():
    from dmtargets.device_cascade import FreeCarrierLoss
    f = FreeCarrierLoss(np.array([1.0, 3.0]), {0: np.array([0.4, 0.6])}, N_grid=(1e18, 1e19, 1e20), nw=300, nq=200)
    r = f.rate[0]
    assert np.all(r > 0) and np.all(np.diff(r[:, 1]) > 0)
