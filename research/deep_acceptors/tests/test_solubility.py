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


def test_charged_interstitial_reference_and_share():
    """An electron taken from the In level at EF = 0.156 costs what the In marker says, and a donor is favoured by a low Fermi level."""
    r = {'Si64': -64., 'metal_Zn': {'E': -5.}, 'int_Zn': {'E': -66.}, 'intq_Zn': {'q': 2, 'E': -76., 'V_far': 1.}}
    lev = {'In': {'ecut90': {'D': 4.}}, 'Zn': {'ecut90': {'E0': -66.2}}}
    e = S.charged_energy(r, lev, 'Zn', S.A.MEASURED['In'])
    assert e == pytest.approx(-76. + 69. + 2 * (1. + 4.) + 6 * S.E_IMAGE)
    assert S.charged_energy(r, lev, 'Zn', 0.) == pytest.approx(e - 2 * S.A.MEASURED['In'])
    assert 0.10 < S.E_IMAGE < 0.12
    f = [S.acceptor_share(r, lev, 'Zn', ef, 1550., 0.319) for ef in (0., .3, .6)]
    assert 0 < f[0] < f[1] < f[2] < 1


def test_far_potential_does_not_depend_on_the_grid_position():
    """The exact average follows an atom that moves off the grid; the far shell of the interstitial cell has more than one atom."""
    L, n = 6., 60
    x = np.stack(np.meshgrid(*[np.arange(n) * L / n] * 3, indexing='ij'), -1)
    def v(p):
        d = x - p; d -= L * np.round(d / L)
        return -80 * np.exp(-(d ** 2).sum(-1) / 0.5)
    out = [S.site_potentials(v(np.array(p)), S.Atoms('Si', positions=[p], cell=[L] * 3, pbc=True), r=1.0)[0] for p in ((3., 3., 3.), (3.003, 3., 3.), (3.04, 2.97, 3.02))]
    assert np.ptp(out) < 1e-3
    s = S.A.cell('Si')
    assert len(S.far_sites(s)) == 1
    s = S.Atoms('Zn', positions=[np.full(3, S.A.A_SI / 2)], cell=s.cell, pbc=True) + s
    assert len(S.far_sites(s)) > 1


def test_vapour_pressure():
    assert S.vapour_pressure('Zn', 1180.) == pytest.approx(1.0) and S.vapour_pressure('In', 1550.) == 0
    assert S.vapour_pressure('Zn', 692.7) == pytest.approx(2.0e-4, rel=0.5)                 # at the melting point: 0.2 mbar
    assert S.vapour_pressure('Hg', 1350.) > S.vapour_pressure('Cd', 1350.) > S.vapour_pressure('Zn', 1350.) > 1
