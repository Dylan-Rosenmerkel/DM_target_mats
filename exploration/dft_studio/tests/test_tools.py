"""Tools with a known right answer."""

import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

from studio import tools as T


def test_diffraction_angles(si):
    peaks = T.xrd(si)
    first = 2 * math.degrees(math.asin(1.5406 / (2 * 5.431 / math.sqrt(3))))
    assert peaks[0]['tt'] == pytest.approx(first, abs=1e-3)
    assert not any(sorted(p['hkl']) == ['0', '0', '2'] for p in peaks), '(002) is extinct in diamond'


def test_diffraction_against_pymatgen(gaas):
    analysis = pytest.importorskip('pymatgen.analysis.diffraction.xrd')
    from pymatgen.io.ase import AseAtomsAdaptor

    ref = analysis.XRDCalculator(wavelength=1.5406).get_pattern(
        AseAtomsAdaptor.get_structure(gaas), two_theta_range=(5, 90)
    )
    mine = {round(p['tt'], 3): p['I'] for p in T.xrd(gaas)}
    for x, y in zip(ref.x, ref.y):
        if y > 1:
            k = min(mine, key=lambda t: abs(t - x))
            assert abs(k - x) < 0.02 and mine[k] == pytest.approx(y, rel=0.02, abs=0.3)


def test_k_points_left_by_symmetry(si):
    assert T.ibz(si, [8, 8, 8]) == 29
    assert T.ibz(si, [4, 4, 4]) == 8


def test_intrinsic_silicon():
    r = T.carriers(1.12, 0.32, 0.55, 11.7, T=np.array([300.0]), valleys=6)
    assert 3e9 < r['n'][0] < 2e10
    assert r['n'][0] == pytest.approx(r['p'][0], rel=1e-6)


def test_dopants_freeze_out():
    r = T.carriers(1.12, 0.32, 0.55, 11.7, Nd=1e16, Ed=0.045, T=np.array([20.0, 300.0]), valleys=6)
    assert r['n'][0] < 0.01e16 and r['n'][1] == pytest.approx(1e16, rel=0.05)


def test_built_in_voltage():
    side = {'gap': 1.12, 'chi': 4.05, 'me': 1.08, 'mh': 0.81, 'eps': 11.7}
    r = T.junction({**side, 'doping': -1e16}, {**side, 'doping': 1e16})
    kT = 0.025852
    nc, nv = (2.5094e19 * m**1.5 for m in (1.08, 0.81))
    assert abs(r['bending_eV']) == pytest.approx(1.12 - kT * math.log(nc * nv / 1e32), abs=2e-3)


def test_solar_limit():
    r = T.shockley_queisser(1.34)
    assert r['efficiency'] == pytest.approx(0.305, abs=0.01)


def test_empirical_pseudopotential_gap():
    m, (k, _, _) = T.epm('Si')
    e = np.asarray(m.bands(k))
    assert e[:, 4].min() - e[:, 3].max() == pytest.approx(0.8, abs=0.05)  # Cohen and Bergstresser, 1966


def test_form_factors_against_computed_atoms():
    """data/check_scattering_factors.py does this for every element; here those the project uses."""
    pytest.importorskip('gpaw')
    path = Path(__file__).parents[1] / 'data' / 'check_scattering_factors.py'
    spec = importlib.util.spec_from_file_location('check_scattering_factors', path)
    check = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(check)
    assert {e: d for e in ('Si', 'As', 'Sr', 'Sn') if (d := check.difference(e)) > 0.02} == {}
