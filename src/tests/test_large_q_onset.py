"""Final-state onset of the impulse-approximation tail (dmtargets.large_q.onset_factor; src/analysis/large_q_onset_calibration.py)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from dmtargets.large_q import onset_factor   # noqa: E402


def test_onset_none_is_the_ia_step():
    x = np.array([-1.0, 0.0, 1e-6, 0.5, 30.0])
    assert np.array_equal(onset_factor(x, None), [0.0, 0.0, 1.0, 1.0, 1.0])


def test_onset_shape():
    x = np.linspace(-1, 60, 500)
    g = onset_factor(x, (5.65, 2.5))
    assert np.all(g[x <= 0] == 0) and np.all(np.diff(g) >= 0) and abs(onset_factor(np.array([5.65]), (5.65, 2.5))[0] - 0.5) < 1e-12
    assert g[-1] > 0.99 and onset_factor(np.array([0.3]), (5.65, 2.5))[0] < 1e-3   # near-gap suppression, unity far above
