"""Cells, surfaces and junctions: geometry that every calculation relies on."""

import itertools
import math
import os

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, graphene, molecule, mx2
from ase.io import read

from studio import REPO, advisor, library, workflow
from studio import structures as S
from studio import tools as T
from studio.files import read_json


def test_round_trip(si):
    a = S.from_dict(S.to_dict(si))
    assert np.allclose(a.cell[:], si.cell[:]) and np.allclose(a.positions, si.positions)


@pytest.mark.parametrize('fmt', ['cif', 'vasp', 'xsf', 'xyz', 'espresso'])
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


# ---------------------------------------------------------------- an order of the magnetic moments
@pytest.fixture
def nickel_oxide():
    """The antiferromagnet NiO in its smallest cell: planes across (111) point up and down in turn."""
    a = 4.17
    cell = a * np.array([[1, 0.5, 0.5], [0.5, 1, 0.5], [0.5, 0.5, 1]])
    place = [[0] * 3, [0.5] * 3, [0.25] * 3, [0.75] * 3]
    return Atoms('Ni2O2', cell=cell, scaled_positions=place, magmoms=[2, -2, 0, 0], pbc=True)


@pytest.mark.parametrize(
    ('plane', 'spacing', 'each'),
    [((1, 1, 1), 1 / 3**0.5, 1), ((0, 0, 1), 1 / 2, 2), ((1, 1, 0), 1 / 8**0.5, 2)],
)
def test_a_surface_keeps_the_order_of_the_moments(nickel_oxide, plane, spacing, each):
    """The plane is meant in the cubic cell of the crystal, although the magnetic cell is another one."""
    bulk_cell = S.oriented(nickel_oxide, plane, tilted=True)
    for at in (bulk_cell, S.slab(nickel_oxide, plane, 8, 10)):
        moments = at.get_initial_magnetic_moments()
        z = np.round(at.positions[:, 2], 3)
        planes = [moments[(z == h) & (at.symbols == 'Ni')] for h in np.unique(z[at.symbols == 'Ni'])]
        heights = np.unique(z[at.symbols == 'Ni'])
        assert np.allclose(np.diff(heights), 4.17 * spacing, atol=2e-3)
        assert all(len(set(p)) == each for p in planes)  # one direction in a plane, or both
        assert moments.sum() == 0
        assert S.min_distance(at)['d'] == pytest.approx(4.17 / 2, abs=1e-3)
        if each == 1:
            assert all(a[0] == -b[0] for a, b in zip(planes, planes[1:]))


def test_an_interface_keeps_the_order_of_the_moments(nickel_oxide):
    whole, a, b, _ = S.interface(nickel_oxide, nickel_oxide, (0, 0, 1), (0, 0, 1), tA=6, tB=6)
    for at in (whole, a, b):
        m = at.get_initial_magnetic_moments()
        assert m.sum() == 0 and (np.abs(m) == 2 * (at.symbols == 'Ni')).all()


def test_moments_can_break_the_cubic_symmetry(nickel_oxide):
    from studio.engines import gpaw

    assert not gpaw._cubic(S.to_dict(nickel_oxide))
    nickel_oxide.set_initial_magnetic_moments(None)
    assert gpaw._cubic(S.to_dict(nickel_oxide))
    nickel = bulk('Ni')
    nickel.set_initial_magnetic_moments([0.8])
    assert gpaw._cubic(S.to_dict(nickel))


@pytest.mark.parametrize('raises', [False, True])
def test_atoms_on_top_of_each_other_have_no_symmetry(monkeypatch, raises):
    """The symmetry search gives up on such a file; the page then has to say what is wrong with it. Loading phonopy makes spglib raise an exception."""
    error = pytest.importorskip('spglib.error')
    monkeypatch.setattr(error, 'OLD_ERROR_HANDLING', not raises, raising=False)
    at = Atoms('Si2', scaled_positions=[[0, 0, 0], [0, 0, 0]], cell=[3, 4, 5], pbc=True)
    assert np.array_equal(S.rotations(at), [np.eye(3), -np.eye(3)])
    assert S.inversion_centre(at) is None
    assert S.analyse(at)['warnings']
    assert workflow.surface(at, (0, 0, 1), 6, 10)[0]


def test_where_hydrogen_ends_a_surface():
    """Silicon gets it, metals and salts do not. On a face with one kind of ion alone whole hydrogen atoms leave charge behind."""
    si, gaas = bulk('Si', 'diamond', a=5.43), bulk('GaAs', 'zincblende', a=5.65)
    s, extra, _ = workflow.surface(si, (1, 1, 1), 10, 12, 'auto')
    assert (
        extra['capped'] == 'both' and extra['surplus'] == pytest.approx([0, 0]) and s.symbols.count('H') == 2
    )
    s, extra, _ = workflow.surface(si, (1, 1, 1), 10, 12, 'auto', tip=True)
    assert extra['capped'] == 'below' and s.symbols.count('H') == 1
    assert s.symbols[int(s.positions[:, 2].argmin())] == 'H'
    for at in (bulk('Cu'), bulk('MgO', 'rocksalt', a=4.21)):
        assert workflow.surface(at, (1, 0, 0), 10, 12, 'auto')[1]['capped'] == 'no'
    assert workflow.surface(gaas, (1, 1, 0), 10, 12, 'auto')[1]['capped'] == 'both'
    assert workflow.surface(gaas, (1, 1, 0), 10, 12, 'auto', tip=True)[1]['capped'] == 'no'
    _, extra, _ = workflow.surface(gaas, (1, 1, 1), 10, 12, 'auto')
    assert extra['capped'] == 'no' and sorted(extra['surplus']) == pytest.approx([-0.25, 0.25])
    assert extra['cuts'][0] in ('Ga on top, As below', 'As on top, Ga below')


def test_a_crystal_that_is_almost_symmetric():
    """The measured SrSn2As2 was refined without inversion. The average of its two halves is what the project uses (dft/SrSn2As2/expt_z.json)."""
    raw = os.path.join(REPO, 'dft', 'SrSn2As2')
    more = S.nearly(read(os.path.join(raw, 'COD_1008468.cif')))
    assert more['symbol'] == 'R-3m' and more['moved'] == pytest.approx(0.0123, abs=2e-4)
    assert S.nearly(more['atoms']) is None  # and now it is exact
    want = read_json(os.path.join(raw, 'expt_z.json'))
    for at in (S.primitive(more['atoms']), S.primitive(S.from_dict(library.get('prj-SrSn2As2')))):
        assert S.analyse(at)['sg_symbol'] == 'R-3m'
        f = at.get_scaled_positions()
        heights = np.array([(p - f[at.numbers == 38][0]).mean() % 1 for p in f])
        for Z, name in ((50, 'zSn'), (33, 'zAs')):
            z = np.sort(heights[at.numbers == Z])
            assert z == pytest.approx([want[name], 1 - want[name]], abs=1e-5)


@pytest.mark.parametrize('cells', [(1, 1, 1), (2, 2, 2), (2, 1, 1)])
def test_small_errors_are_averaged_away(cells):
    perfect = bulk('Si', 'diamond', 5.43, cubic=True).repeat(cells)
    rng = np.random.default_rng(2)
    at = perfect.copy()
    at.positions += rng.normal(0, 0.006, (len(at), 3))
    at.set_cell(at.cell[:] @ (np.eye(3) + rng.normal(0, 5e-4, (3, 3))), scale_atoms=True)
    more = S.nearly(at)
    assert more['symbol'] == 'Fd-3m' and len(more['atoms']) == 8 and more['moved'] < 0.03
    assert more['atoms'].cell.cellpar()[:3] == pytest.approx([5.43] * 3, abs=0.005)
    assert T.edit(at, 'symmetrise', {}).get_volume() == pytest.approx(more['atoms'].get_volume())
    assert S.nearly(perfect) is None
    with pytest.raises(S.StructureError):
        T.edit(perfect, 'symmetrise', {})


def test_the_nearest_copy_of_an_atom():
    """Against a search through all lattice vectors, for skewed cells with and without empty space."""
    rng = np.random.default_rng(3)
    for i in range(60):
        cell, flat = 4 * rng.normal(size=(3, 3)) + 3 * np.eye(3), [[], [2], [0], [1, 2]][i % 4]
        if abs(np.linalg.det(cell)) < 30:
            continue
        steps = [range(-6, 7) if k not in flat else (0,) for k in range(3)]
        vectors = np.array([n for n in itertools.product(*steps) if any(n)]) @ cell
        assert S.apart(cell, flat) == pytest.approx(np.linalg.norm(vectors, axis=1).min())
    assert S.apart(np.eye(3), [0, 1, 2]) == math.inf


@pytest.mark.parametrize('name', ['cur-Bi2Te3-tetradymite', 'prj-SrSn2As2', 'cur-TaAs-taas', 'cur-P-blackp'])
def test_copies_are_far_apart_in_skewed_cells_too(name):
    """The edges of these cells are long and their differences short: 10.5 and 4.4 A in Bi2Te3, which one cell alone once passed for enough."""
    at = S.primitive(S.from_dict(library.get(name)))
    n = S.repeats(at.cell[:], len(at), [], 10.0, 135)
    assert S.apart(at.cell[:] * np.array(n)[:, None]) > 9.8
    p = advisor.advise(at, 'phonons')['params']
    assert p['options']['supercell'] == n
    big = S.primitive(at)
    defect = workflow.defect(big, 'vacancy', {'index': 0, 'conventional': False})[0]
    assert S.apart(defect.cell[:]) > 7.5


def test_repeats():
    cubic = 4.0 * np.eye(3)
    assert S.repeats(cubic, 1, [], 10.0) == [3, 3, 3] and S.repeats(cubic, 1, [2], 10.0) == [3, 3, 1]
    # as far as the atoms allow, and equal edges stay equal
    assert S.repeats(cubic, 10, [], 10.0, 100) == [2, 2, 2] and S.repeats(cubic, 10, [], 10.0, 60) == [
        1,
        1,
        1,
    ]
    # a long cell is repeated across its short edges only
    assert S.repeats(np.diag([3.0, 4.0, 21.0]), 5, [], 10.0) == [4, 3, 1]
    assert S.repeats(np.diag([12.0, 13.0, 14.0]), 500, [], 10.0, 100) == [1, 1, 1]


@pytest.mark.parametrize('group', [227, 'F d -3 m', 'Fd-3m'])
def test_a_space_group_by_number_or_by_name(group):
    """Both mean the origin that papers use (choice 2 of the International Tables), where diamond has its atoms at 1/8."""
    diamond = S.from_dict(
        {'cellpar': [5.431] * 3 + [90] * 3, 'spacegroup': group, 'sites': [['Si', 0.125, 0.125, 0.125]]}
    )
    assert len(diamond) == 8
    assert S.min_distance(diamond)['d'] == pytest.approx(5.431 * 3**0.5 / 4)


@pytest.mark.parametrize('plane', [(0, 0, 1), (1, 1, 0), (1, 1, 1)])
def test_a_left_handed_cell_gives_the_same_surface(nickel_oxide, plane):
    turned = Atoms(
        nickel_oxide.symbols,
        cell=nickel_oxide.cell[[1, 0, 2]],
        scaled_positions=nickel_oxide.get_scaled_positions()[:, [1, 0, 2]],
        magmoms=nickel_oxide.get_initial_magnetic_moments(),
        pbc=True,
    )
    assert np.linalg.det(turned.cell[:]) * np.linalg.det(nickel_oxide.cell[:]) < 0
    a, b = S.slab(nickel_oxide, plane), S.slab(turned, plane)
    assert len(a) == len(b)
    assert a.info['thickness'] == pytest.approx(b.info['thickness'])


# ---------------------------------------------------------------- k-points without zero momentum
def favours(at, repeats, size):
    """Whether the mesh without zero momentum treats equal directions differently, from the definition: waves along vectors R of the larger crystal
    that symmetry turns into each other must have the same sum over the mesh."""
    from ase.dft.kpoints import monkhorst_pack

    k, N = monkhorst_pack(size), np.diag(repeats)
    R = np.array([[i, j, m] for i in range(-2, 3) for j in range(-2, 3) for m in range(-2, 3)])
    total = np.cos(2 * np.pi * k @ R.T).sum(axis=0)
    for turn in S.spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers))['rotations']:
        big = np.linalg.inv(N) @ turn @ N
        if np.allclose(big, np.rint(big)) and not np.allclose(
            np.cos(2 * np.pi * k @ (R @ big.T).T).sum(axis=0), total
        ):
            return True
    return False


@pytest.mark.parametrize(
    'at, repeats, size, needed',
    [
        (bulk('Si'), [3, 3, 3], [2, 2, 2], True),  # its atoms feel 7 meV/A at rest without zero momentum
        (bulk('Si', cubic=True), [2, 2, 2], [2, 2, 2], False),
        (bulk('Si'), [3, 3, 3], [3, 3, 3], False),
        (bulk('Fe'), [2, 2, 2], [4, 4, 4], False),
        (mx2('MoS2', vacuum=8), [4, 4, 1], [2, 2, 1], True),
        (bulk('ZnO', 'wurtzite', a=3.25, c=5.2), [2, 2, 1], [3, 3, 4], False),
        (
            Atoms('NaCl', scaled_positions=[[0, 0, 0], [0.5] * 3], cell=[3, 3.5, 4], pbc=True),
            [1, 1, 1],
            [2, 4, 1],
            False,
        ),
    ],
)
def test_when_a_mesh_must_hold_zero_momentum(at, repeats, size, needed):
    at.pbc = True
    assert S.zero_needed(at, repeats, size) == needed == favours(at, repeats, size)


@pytest.mark.parametrize('size', [(1, 1, 1), (2, 2, 2), (2, 2, 1), (3, 3, 3), (4, 3, 2), (5, 5, 1)])
def test_k_points_that_only_time_makes_alike(size):
    """Against a count of the meshes themselves."""
    from ase.dft.kpoints import monkhorst_pack

    for zero in (True, False):
        k = monkhorst_pack(size)
        if zero:
            k = k + [(1 - q % 2) / (2 * q) for q in size]
        pairs = {frozenset((tuple(np.round(x % 1, 6) % 1), tuple(np.round(-x % 1, 6) % 1))) for x in k}
        assert S.distinct(size, zero) == len(pairs), (size, zero)


@pytest.mark.parametrize('order', [(0, 1, 2), (1, 2, 0), (2, 0, 1), (1, 0, 2)])
def test_a_layer_from_a_file_is_laid_flat(order):
    """The same single layer with its empty space along each vector, that vector leaning over, and the cell cutting through the layer."""
    layer = mx2('MoS2', a=3.16, thickness=3.17, vacuum=8)
    layer.pbc = True
    at = layer.copy()
    at.set_cell([layer.cell[0], layer.cell[1], layer.cell[2] + 0.4 * layer.cell[0]])
    at.positions[:, 2] += 9.0
    at.wrap()
    x, cell = at.get_scaled_positions()[:, order], at.cell[list(order)]
    turned = Atoms(
        at.numbers,
        scaled_positions=x,
        cell=cell @ np.linalg.qr(np.random.default_rng(3).random((3, 3)))[0],
        pbc=True,
    )
    flat = S.laid_flat(turned)
    assert S.vacuum_axis(flat) == 2 and S.layer_height(flat) == pytest.approx(layer.cell[2, 2])
    # every distance within the layer is as before
    near = lambda a: np.sort(a.repeat((3, 3, 1)).get_all_distances(mic=True).ravel())  # noqa: E731
    assert near(flat) == pytest.approx(near(layer), abs=1e-6)
    assert S.laid_flat(flat) is flat and S.laid_flat(bulk('Si')).cell[:] == pytest.approx(bulk('Si').cell[:])


@pytest.mark.parametrize(
    ('at', 'bonds', 'contacts'),
    [
        (bulk('PbS', 'rocksalt', a=5.936), [6, 6], [6, 6]),
        (
            bulk('LiH', 'rocksalt', a=4.083),
            [6, 6],
            [18, 6],
        ),  # twelve Li are near each Li, but ions do not bond with their like
        (bulk('TlBr', 'cesiumchloride', a=3.986), [8, 8], [8, 8]),
        (bulk('TlCl', 'cesiumchloride', a=3.834), [8, 8], [8, 8]),  # in units of the radii Tl-Tl is shorter
        (bulk('PbF2', 'fluorite', a=5.94), [8, 4, 4], [8, 4, 4]),
        (bulk('Al', 'fcc', a=4.05), [12], [12]),
        (bulk('Ar', 'fcc', a=5.31), [0], [0]),
    ],
    ids=['PbS', 'LiH', 'TlBr', 'TlCl', 'PbF2', 'Al', 'Ar'],
)
def test_long_bonds_are_bonds(at, bonds, contacts):
    """Neighbours in contact count as bonded even where their distance is a little more than 1.18 covalent radii; atoms of a noble gas do not."""
    assert np.bincount(S.bonded(at)[0], minlength=len(at)).tolist() == bonds
    assert np.bincount(S.neighbours(at)[0], minlength=len(at)).tolist() == contacts
    assert bool(S.view(S.conventional(at))['bonds']) == (max(bonds) > 0)


def test_metal_atoms_with_non_metals_on_one_side_keep_their_metal_bonds():
    """Three Se sit below each In of InSe and a second In above it; three C sit on one side of each Cr of Cr2AlC, Al and Cr on the other. In MgO and
    TiO2 the oxygen is all around, and at a cut through MgO the metal atoms do not begin to bond either."""
    from ase.spacegroup import crystal as grown

    def pairs(at):
        return {''.join(sorted((at.symbols[a], at.symbols[b]))) for a, b in zip(*S.bonded(at)[:2])}

    selenide = grown(
        ['In', 'Se'],
        [(1 / 3, 2 / 3, 0.1666), (1 / 3, 2 / 3, 0.5909)],
        spacegroup=194,
        cellpar=[4.0, 4.0, 16.64, 90, 90, 120],
    )
    assert pairs(selenide) == {'InSe', 'InIn'}
    assert np.bincount(S.bonded(selenide)[0]).tolist() == [4] * 4 + [3] * 4
    assert pairs(S.from_dict(library.get('cur-Cr2AlC-max211'))) == {'CCr', 'AlCr', 'CrCr'}
    assert pairs(S.from_dict(library.get('cur-TiO2-rutile'))) == {'OTi'}
    assert pairs(S.slab(bulk('MgO', 'rocksalt', a=4.21), (1, 0, 0), 8, 12)) == {'MgO'}


def test_long_bonds_leave_others_alone():
    """The longer reach is for the pair of elements that needs it: nothing changes for crystals and molecules whose atoms all have a neighbour."""
    for at in (bulk('Si'), bulk('NaCl', 'rocksalt', a=5.64), molecule('CH3CH2OH')):
        assert S.long_bonds(at) == {}


def test_a_molecule_is_drawn_with_the_bonds_that_make_it_one():
    """The two atoms of H2 and of F2 lay side by side without a stick, and a dot of PbS was a cloud of loose atoms."""
    for name in ('H2', 'F2', 'CH4'):
        at = molecule(name, vacuum=4, pbc=True)
        assert len(S.view_molecules(at, T.molecules(at))['bonds']) == len(at) - 1
    cube = bulk('PbS', 'rocksalt', a=5.936, cubic=True)
    cube.center(vacuum=5)
    edges = S.view_molecules(cube, T.molecules(cube))['bonds']
    assert len(edges) == 12  # those of a cube, and none between two atoms of lead
    assert all(cube.symbols[a] != cube.symbols[b] for a, b in edges)


def test_light_structures_are_doubted_only_where_nothing_touches():
    """A molecule in a box and COF-108 (0.17 g/cm3) are complete; a cell given in the wrong unit is not."""

    def doubted(at):
        return any('low density' in x for x in S.analyse(at)['warnings'])

    benzene = molecule('C6H6', vacuum=6)
    benzene.pbc = True
    assert not doubted(benzene)
    assert not doubted(S.from_dict(library.get('por-cof-108')))
    stretched = bulk('Si', a=5.431 * 2.2, cubic=True)
    assert doubted(stretched)
