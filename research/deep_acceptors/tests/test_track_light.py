import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import track_light as TL                                     # noqa: E402

MIRROR = np.ones((2, 2)); BLACK = np.zeros((2, 2))


def test_electron_range_and_threshold():
    """CSDA path length of 1 MeV and 100 keV electrons in Si: 0.23 cm and 78 um (NIST ESTAR, within 8 %); light starts at 23 keV."""
    for T, R in ((1.0, 0.235), (0.1, 0.0078)):
        e = np.linspace(1e-3, T, 20000)
        assert abs(np.trapezoid(1 / TL.stopping(e), e) / R - 1) < 0.08
    assert abs(TL.threshold_MeV() - 0.0234) < 5e-4


def test_reflection():
    """Bare Si: normal incidence ((n-1)/(n+1))^2, total reflection beyond 17 degrees; a lossless oxide keeps it total; doped layers absorb."""
    n = TL.N_SI
    assert abs(TL.reflect(0.3, 1.0, []) - ((n - 1) / (n + 1))**2) < 1e-9
    assert abs(TL.reflect(0.3, np.cos(np.radians(20)), []) - 1) < 1e-9
    clear = lambda E: 2.1 + 0j                               # noqa: E731
    assert abs(TL.reflect(0.3, 0.5, [(clear, 1e-4)]) - 1) < 1e-6
    assert TL.reflect(0.3, 0.5, [(lambda E: TL.drude(E, 1e20, 80.0), 1e-4)]) < 0.9


def test_photon_limits():
    """Black faces: only one flight, so the absorbed fraction is small for weak absorption; mirrors: everything is absorbed if the path allows."""
    rng = np.random.default_rng(0)
    tr = TL.tracks(200, 1.0, rng)
    al = lambda e: np.full_like(e, 5.0)                      # noqa: E731
    f_mirror = TL.light(tr, al, MIRROR, MIRROR, rng, n_ph=20000)[3]
    f_black = TL.light(tr, al, BLACK, BLACK, rng, n_ph=20000)[3]
    assert f_mirror > 0.999 and 0.05 < f_black < 0.4
