import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
import numpy as np
import site_deform as D


def test_one_material_with_a_stretched_and_a_squeezed_half():
    c, sym, frac = D.cell('GaAs', 5.7, 5.7, 0.02)
    z = np.array([f[2] for f in frac]) * c[2][2]; d = np.diff(np.r_[z, c[2][2]])
    assert len(sym) == 16 and sym.count('Ga') == sym.count('As') == 8
    assert np.allclose(d[:8], 5.7 / 4 * np.exp(0.02)) and np.allclose(d[8:], 5.7 / 4 * np.exp(-0.02))
    v = np.where(np.arange(16) < 8, 0.06, 0.0)                         # potential 0.06 eV higher in the stretched half
    assert abs((D.mid(v, 4) - D.mid(v, 12)) / 0.04 - 1.5) < 1e-9
