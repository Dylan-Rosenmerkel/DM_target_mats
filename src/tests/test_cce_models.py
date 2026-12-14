"""Back-contact collection model: the Auger term must use the free-electron density of the model's own statistics."""
import numpy as np

from dmtargets import cce_models as cm


def test_free_electrons_fd_full_ionization_above_mott():
    N = np.array([1e20, 3e20])
    n = cm.free_electrons_fd(N, 135.0)
    assert np.allclose(n, N, rtol=0.02)                 # degenerate and above the Mott transition: all donors ionized
    assert np.all(cm.ionized(N, 135.0) < 0.4 * N)        # the Boltzmann formula saturates near Nc (why H4 must not use it)


def test_h4_auger_coefficient_moves_the_collection_depth():
    z = np.linspace(0, 8, 801)
    dop = dict(z_p=0.6, lam1=0.47, lam2=0.7)
    c_lo = cm.crossings(z, cm.cce('H4', z, C_auger=0.28e-31, **dop))
    c_hi = cm.crossings(z, cm.cce('H4', z, C_auger=2.8e-31, **dop))
    assert np.all(np.isfinite(c_lo)) and np.all(np.isfinite(c_hi))
    assert c_hi[1] > c_lo[1]                              # stronger Auger -> holes die deeper -> 50% point moves inward
