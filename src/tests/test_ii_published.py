import numpy as np
from dmtargets import ii_published as IP


def test_published_values():
    # Kamakura 1994: 1e11 (E-1.1)^4.6; Kunikiyo 1996: 1.14e12 (E-1.49)^3.4 (s^-1, E in eV)
    assert np.isclose(IP.rate(2.1, 0), 1e11)
    assert np.isclose(IP.rate(2.49, 1), 1.14e12)
    assert IP.rate(1.0, 0) == 0 and IP.rate(1.4, 1) == 0


def test_blend_switches_at_crossing():
    E = np.linspace(1.0, 12.0, 1101)
    g = 1e14 * np.ones_like(E)
    r, Ex = IP.blend(E, g, 0)
    assert Ex is not None and np.isclose(IP.rate(Ex, 0), 1e14, rtol=0.05)
    assert np.allclose(r[E < Ex], IP.rate(E[E < Ex], 0)) and np.allclose(r[E >= Ex], 1e14)
