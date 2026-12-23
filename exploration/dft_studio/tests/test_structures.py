"""Cells, surfaces and junctions: geometry that every calculation relies on."""

import numpy as np
import pytest
from ase.build import bulk, graphene

from studio import advisor
from studio import structures as S


def test_round_trip(si):
    a = S.from_dict(S.to_dict(si))
    assert np.allclose(a.cell[:], si.cell[:]) and np.allclose(a.positions, si.positions)


@pytest.mark.parametrize('fmt', ['cif', 'vasp', 'xsf'])
def test_formats(gaas, fmt):
    text = S.write(gaas, fmt)
    back = S.parse(text)
    assert back.get_chemical_formula() == gaas.get_chemical_formula()
    assert back.get_volume() == pytest.approx(gaas.get_volume(), rel=1e-4)


def test_primitive_cell_of_a_supercell(si):
    big = si.repeat((2, 2, 2))
    assert len(S.primitive(big)) == 2
    assert S.analyse(big)['reducible'] == 8


def test_space_group(si, gaas):
    assert S.analyse(si)['spacegroup'] == 227
    assert S.analyse(gaas)['spacegroup'] == 216


def test_bad_structures_are_refused():
    with pytest.raises(S.StructureError):
        S.from_dict({'cell': [[1, 0, 0], [2, 0, 0], [0, 0, 1]], 'atoms': [['Si', 0, 0, 0]]})
    with pytest.raises(S.StructureError):
        S.from_dict({'cell': np.eye(3).tolist(), 'atoms': [['Xx', 0, 0, 0]]})


@pytest.mark.parametrize('hkl', [(0, 0, 1), (1, 1, 0), (1, 1, 1), (2, 1, 1)])
def test_slab_keeps_the_density_of_the_crystal(si, hkl):
    s = S.slab(si, hkl, 14, 12)
    area = np.linalg.norm(np.cross(s.cell[0], s.cell[1]))
    planes = s.info['nperiods'] * s.info['period']
    assert len(s) / (area * planes) == pytest.approx(2 / si.get_volume(), rel=1e-6)
    d = s.get_all_distances(mic=True)
    assert d[d > 0].min() == pytest.approx(5.431 * np.sqrt(3) / 4, abs=1e-3)


def test_hydrogen_caps(si):
    s = S.slab(si, (1, 1, 1), 10, 12, passivate=True)
    h = [i for i, e in enumerate(s.get_chemical_symbols()) if e == 'H']
    assert len(h) == 2
    near = [np.sort(s.get_distances(i, range(len(s)), mic=True))[1] for i in h]
    assert all(1.3 < x < 1.7 for x in near)


def test_interface_of_matched_crystals(alas, gaas):
    a, b = S.oriented(alas, (1, 1, 0)), S.oriented(gaas, (1, 1, 0))
    m = S.match(a, b)[0]
    assert m['strain'] < 0.002
    s, ra, rb, _ = S.interface(alas, gaas, (1, 1, 0), (1, 1, 0), tA=8, tB=8, m=m)
    assert np.allclose(ra.cell[:2], rb.cell[:2])
    d = s.get_all_distances(mic=True)
    assert d[d > 0].min() > 2.3  # no atoms on top of each other at the seams
    count = {e: s.get_chemical_symbols().count(e) for e in ('Al', 'Ga', 'As')}
    assert count['As'] == count['Al'] + count['Ga']


def test_character(si, benzene):
    assert advisor.character(si)[0] == 'solid'
    assert advisor.character(benzene)[0] == 'molecule'


def test_k_grid_follows_the_cell(si):
    k = advisor.kgrid(si.cell[:], 0.2)
    b = np.linalg.norm(2 * np.pi * np.linalg.inv(si.cell[:]).T, axis=1)
    assert all(x / n <= 0.2 + 1e-9 for x, n in zip(b, k))


def test_molecules_are_drawn_whole():
    """Naphthalene: two molecules of 18 atoms, on the corners and on one face centre of the cell."""
    from studio import library
    from studio import tools as T

    at = S.from_dict(library.get('mol-naphthalene'))
    units = T.molecules(at)
    assert [u['natoms'] for u in units] == [18, 18] and all(u['finite'] for u in units)
    v = S.view_molecules(at, units)
    assert len(v['atoms']) % 18 == 0 and len(v['atoms']) > 36
    bonds = np.zeros(len(v['atoms']), int)
    for a, b in v['bonds']:
        bonds[a] += 1
        bonds[b] += 1
    expected = {'H': 1, 'C': 3}  # no broken bond anywhere
    assert all(bonds[i] == expected[a[0]] for i, a in enumerate(v['atoms']))


@pytest.mark.parametrize(
    ('symbols', 'text'),
    [
        (['O', 'O', 'Si'], 'SiO2'),
        (['H', 'H', 'H', 'N'], 'NH3'),
        (['As', 'As', 'Sn', 'Sn', 'Sr'], 'SrSn2As2'),
        (['As', 'Ga'], 'GaAs'),
        (['O'] * 4 + ['Al', 'Al', 'Mg'], 'MgAl2O4'),
        (['H'] * 6 + ['O', 'C', 'C'], 'C2H6O'),
        (['O'] * 3 + ['C', 'Ca'], 'CaCO3'),
        (['Cl', 'Na'], 'NaCl'),
        (['Xx', 'Si'], 'XxSi'),
    ],
)
def test_formulas_are_written_the_usual_way(symbols, text):
    assert S.write_formula(symbols, reduce=True) == text


def test_molecular_crystals_show_the_molecule():
    from studio import library

    assert S.formula(S.from_dict(library.get('mol-naphthalene'))) == 'C10H8'
    assert S.formula(S.from_dict(library.get('mol-g2-h2'))) == 'H2'  # longer than twice the covalent radius
    assert S.formula(S.from_dict(library.get('cur-GaAs-zincblende'))) == 'GaAs'


def test_the_path_of_a_layer_stays_in_its_plane():
    """The usual path of a hexagonal crystal also climbs along z, where the bands of a layer do not change."""
    at = graphene(vacuum=7.5)
    at.pbc = True
    points = {'G': [0, 0, 0], 'M': [0.5, 0, 0], 'K': [1 / 3, 1 / 3, 0]}
    for turn in ([0, 1, 2], [2, 0, 1]):  # also when the empty direction is the first one
        x = at.copy()
        x.set_cell(at.cell[turn], scale_atoms=False)
        p = x.cell.bandpath(npoints=40, **S.path_options(x))
        assert p.path == 'GMKG'
        assert np.abs(p.kpts[:, turn.index(2)]).max() == 0
        for name, k in points.items():
            assert np.allclose(p.special_points[name], np.array(k)[turn])
    assert S.path_options(at, 'KGM') == {'path': 'KGM', 'pbc': (True, True, False)}
    assert S.path_options(at, 'GAH') == {'path': 'GAH'}  # asked for on purpose
    assert S.path_options(bulk('Si')) == {} and S.path_arguments(bulk('Si'), 'GX') == "path='GX', "
