import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'dft'))
S = pytest.importorskip('solubility')

ATOMS = {'Al': 1, 'Cu': 1, 'Ag': 1, 'Au': 1, 'Be': 2, 'Mg': 2, 'Zn': 2, 'Cd': 2, 'Tl': 2, 'In': 1, 'Ga': 4, 'Hg': 1}
DENSITY = {'Al': 2.70, 'Cu': 8.96, 'Ag': 10.49, 'Au': 19.3, 'Be': 1.85, 'Mg': 1.74, 'Zn': 7.14, 'Cd': 8.65, 'Tl': 11.85, 'In': 7.31, 'Ga': 5.91, 'Hg': 14.2}


@pytest.mark.parametrize('el', list(S.METALS))
def test_metal_cells_have_the_right_density(el):
    s = S.METALS[el]()
    assert len(s) == ATOMS[el]
    assert s.get_masses().sum() / s.get_volume() * 1.66054 == pytest.approx(DENSITY[el], rel=0.03)


def test_interstitial_site_is_tetrahedral_and_empty():
    s = S.A.cell('Si')
    s = S.Atoms('Cd', positions=[np.full(3, S.A.A_SI / 2)], cell=s.cell, pbc=True) + s
    d = np.sort(s.get_distances(0, range(1, 65), mic=True))
    assert np.allclose(d[:4], S.A.A_SI * 3 ** .5 / 4) and d[4] > d[0] + 0.3


def test_table_reference_and_sign():
    r = {'Si64': -64., 'metal_In': {'E': -5.}, 'metal_Cd': {'E': -5.}, 'int_Cd': {'E': -66.}}
    t = S.table(r, {'In': {'ecut90': {'E0': -67.}}, 'Cd': {'ecut90': {'E0': -66.8}}, 'Zn': {'E0': 0.}})
    assert t['In'][0] == pytest.approx(1.0) and t['Cd'][0] == pytest.approx(1.2) and t['Cd'][1] == pytest.approx(3.0)
    assert t['In'][2] == [S.N_IN] * 2 and t['Cd'][2][0] < t['Cd'][2][1] < S.N_IN      # costs more energy: less soluble, more so when cooler
