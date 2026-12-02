import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dmtargets.eph import epw_energy_tables, KB_EV


def _write(path, rows):
    with open(path, 'w') as f:
        f.write('# Electron lifetime (meV)\n#  ik ibnd E imode ImSigma\n')
        for r in rows:
            f.write('%9d %9d %22.14E %9d %22.14E\n' % r)


def test_epw_tables_emission_absorption_split(tmp_path):
    hw = [0.02, 0.06]; T = 163.0
    n = 1 / np.expm1(np.array(hw) / (KB_EV * T))
    A, B = np.array([1.0, 2.0]), np.array([0.5, 0.3])          # meV: emission / absorption kernels per branch
    states = [(1, 5, 1.23), (2, 4, -0.47)]                        # an electron 0.2 eV above the CBM (1.0), a hole 0.5 eV below the VBM (0)
    cold = [(k, b, e, m + 1, A[m]) for k, b, e in states for m in range(2)]
    hot = [(k, b, e, m + 1, (n[m] + 1) * A[m] + n[m] * B[m]) for k, b, e in states for m in range(2)]
    _write(tmp_path / 'c', cold); _write(tmp_path / 'h', hot)
    t = epw_energy_tables(tmp_path / 'c', tmp_path / 'h', hw, T, vbm=0.0, cbm=1.0, de=0.1, emax=1.0)
    conv = 2e-3 / 6.582119569e-16
    for kind, Ekin in ((0, 0.25), (1, 0.45)):
        E, em, ab, hwm = t[kind]
        assert len(E) == 1 and abs(E[0] - Ekin) < 1e-9
        assert np.isclose(em[0], conv * np.sum((n + 1) * A))
        assert np.isclose(ab[0], conv * np.sum(n * B))
        assert np.isclose(hwm[0], np.sum((n + 1) * A * hw) / np.sum((n + 1) * A))
