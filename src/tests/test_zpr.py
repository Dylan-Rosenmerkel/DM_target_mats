import pytest
import numpy as np


def test_zg_msd_matches_zero_point_amplitude():
    """Special-displacement (ZG) configuration reproduces the T=0 mean-square displacement of the same phonon set."""
    pytest.importorskip("ase")   # needs the dft layer (pip install -e .[dft])
    from ase.build import bulk
    from ase.calculators.emt import EMT
    from dftkit.zpr import force_constants, zg_displacements

    def forces(a):
        a.calc = EMT()
        return a.get_forces()
    ph = force_constants(bulk('Cu', 'fcc', a=3.61), np.diag([3, 3, 3]), forces)
    _, d, _ = zg_displacements(ph)
    ph.run_mesh([3, 3, 3], is_gamma_center=True, with_eigenvectors=True, is_mesh_symmetry=False)
    ph.run_thermal_displacements(temperatures=[0], freq_min=0.2)
    ref = np.asarray(ph.thermal_displacements.thermal_displacements)[0].sum()
    assert abs(np.mean(np.sum(d ** 2, axis=1)) - ref) < 0.01 * ref
