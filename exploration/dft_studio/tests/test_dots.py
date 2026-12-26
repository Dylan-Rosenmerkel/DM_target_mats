"""Quantum dots: what is cut out, what closes the surface, and how dots stand in a film."""

import itertools
from collections import Counter

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, graphene, mx2

from studio import dots
from studio import structures as S
from studio import tools as T

SI = bulk('Si', a=5.431)
PBS = bulk('PbS', 'rocksalt', a=5.936)
INP = bulk('InP', 'zincblende', a=5.869)
CDSE = bulk('CdSe', 'wurtzite', a=4.299, c=7.01)
CSPBBR3 = Atoms(
    'CsPbBr3',
    scaled_positions=[(0.5, 0.5, 0.5), (0, 0, 0), (0.5, 0, 0), (0, 0.5, 0), (0, 0, 0.5)],
    cell=[5.87] * 3,
    pbc=True,
)


def layer(at):
    at.center(vacuum=8.0, axis=2)
    at.pbc = True
    return at


def named(at, name):
    """The number of the centre with this name."""
    return [w['name'] for w in dots.centres(dots.body_of(at))].index(name)


# ---------------------------------------------------------------- what is cut out
@pytest.mark.parametrize(
    ('width', 'formula'),
    [(9.6, 'Si29H36'), (11.2, 'Si35H36'), (14.6, 'Si87H76'), (17.4, 'Si147H100')],
)
def test_silicon_dots_of_the_literature(width, formula):
    """Spheres around an atom of silicon give the series of dots that many papers calculate."""
    dot = dots.build(SI, width=width, centre=named(SI, 'on Si'))
    count = Counter(dot.get_chemical_symbols())
    assert f'Si{count["Si"]}H{count["H"]}' == formula
    i = S.neighbours(dot)[0]
    bonds = np.bincount(i, minlength=len(dot))
    assert (bonds[: count['Si']] == 4).all() and (bonds[count['Si'] :] == 1).all()


def test_small_dots_choose_a_centre_that_holds():
    """Around an atom of silicon nothing 7 A wide holds together, around a hole ten atoms do: adamantane made of silicon."""
    dot = dots.build(SI, width=7.0)
    assert (dot.get_chemical_formula(), dot.info['centre']) == ('H16Si10', 'on a hole')
    with pytest.raises(S.StructureError, match='wider'):
        dots.build(SI, width=7.0, centre=named(SI, 'on Si'))


def test_flakes_of_graphene_are_known_molecules():
    """Hexagons around a ring: circumcoronene with zigzag edges, hexabenzocoronene with armchair edges."""
    sheet = layer(graphene())
    assert dots.build(sheet, 'hexagon', 12).get_chemical_formula() == 'C54H18'
    assert dots.build(sheet, 'hexagon2', 12).get_chemical_formula() == 'C42H18'


@pytest.mark.parametrize('at', [PBS, CDSE], ids=['PbS', 'CdSe'])
def test_every_shape_takes_the_same_space(at):
    """The width is that of the sphere with the same volume, so that a dot holds as many atoms whatever its shape: on average over places for the centre
    exactly the density of the crystal, apart from the few atoms that fall off at corners."""
    crystal = dots.body_of(at)
    volume, places = crystal.get_volume() / len(crystal), np.random.default_rng(1).random((12, 3))
    for shape in dots.shapes(crystal):
        n = np.mean([len(dots.Core(crystal, shape['id'], 30.0, x).places) for x in places])
        assert n == pytest.approx(np.pi / 6 * 30**3 / volume, rel=0.06), shape


def test_shapes_follow_the_crystal():
    names = lambda at: {s['id'] for s in dots.shapes(dots.body_of(at))}  # noqa: E731
    assert 'octahedron' in names(PBS) and 'tetrahedron' not in names(PBS)
    assert {'tetrahedron', 'tetrahedron2'} <= names(INP)
    assert names(CDSE) == {'sphere', 'block'}
    assert names(layer(graphene())) == {'sphere', 'hexagon', 'hexagon2'}
    assert {'triangle', 'triangle2'} <= names(layer(mx2('MoS2', a=3.18, thickness=3.13)))


def test_no_atom_hangs_by_one_bond():
    for at, shape in itertools.product((SI, PBS, INP, CDSE), ('sphere', 'octahedron')):
        core = dots.Core(dots.body_of(at), shape, 16.0, (0, 0, 0))
        inside = set(core.places)
        assert min(sum(q in inside for q in core.bonds(k)) for k in inside) >= 2


def test_own_faces():
    """Families of planes with own distances: with the corners of the cube far away nothing changes, and a cut makes it smaller."""
    crystal = dots.body_of(PBS)
    cube, _, corner = dots.normals(crystal, {(1, 0, 0): 1.0, (1, 1, 1): 9.0})
    assert corner == pytest.approx(
        3**0.5 / 2 * (4 / 3 * np.pi) ** (1 / 3)
    )  # half the diagonal of a cube with the volume of the unit sphere
    assert len(cube) == 14
    with pytest.raises(S.StructureError, match='do not close'):
        dots.normals(dots.body_of(CDSE), {(0, 0, 1): 1.0})


# ---------------------------------------------------------------- closing the surface
@pytest.mark.parametrize(
    ('at', 'known'),
    [
        (PBS, {'Pb': 2, 'S': -2}),
        (INP, {'In': 3, 'P': -3}),
        (CSPBBR3, {'Cs': 1, 'Pb': 2, 'Br': -1}),
        (bulk('SnO2', 'fluorite', a=4.9), {'Sn': 4, 'O': -2}),
        (bulk('PbO', 'rocksalt', a=5.0), {'Pb': 2, 'O': -2}),
        (SI, None),
        (bulk('SiC', 'zincblende', a=4.36), None),
        (bulk('Cu'), None),
        (bulk('NiAl', 'cesiumchloride', a=2.88), None),
    ],
    ids=['PbS', 'InP', 'CsPbBr3', 'SnO2', 'PbO', 'Si', 'SiC', 'Cu', 'NiAl'],
)
def test_electrons_given_and_taken(at, known):
    assert dots.charges(at) == known


@pytest.mark.parametrize('at', [PBS, INP, CDSE, CSPBBR3], ids=['PbS', 'InP', 'CdSe', 'CsPbBr3'])
def test_the_electrons_add_up(at):
    """Whatever the centre and the way to close it: ions with the charges of the crystal, halides -1 and hydrogen +1 make a neutral dot, with an even
    number of electrons, and no two atoms of the surface touch."""
    q = dots.charges(at) | {'H': 1, 'Cl': -1}
    for n, _ in enumerate(dots.centres(dots.body_of(at))):
        for cover in ('least', 'full'):
            dot = dots.build(at, width=13.0, centre=n, cover=cover)
            assert dot.info['left'] == 0
            assert sum(q[e] for e in dot.get_chemical_symbols()) == 0
            assert sum(dot.numbers) % 2 == 0
            outer = dot[dot.info['inner'] :]
            assert len(outer) < 2 or (S.min_distance(outer) or {'ratio': 9})['ratio'] > 1.15


def test_what_does_not_fit_is_said():
    """A dot without anything on its surface keeps its charge, and the page can say so."""
    dot = dots.build(PBS, width=13.0, centre=named(PBS, 'on Pb'), closing='none')
    count = Counter(dot.get_chemical_symbols())
    assert dot.info['left'] == 2 * (count['Pb'] - count['S']) != 0


def test_halogens_sit_where_the_next_anion_would_be():
    dot = dots.build(PBS, 'octahedron', 14.0, centre=named(PBS, 'on Pb'))
    lead, chlorine = dot[dot.symbols == 'Pb'], dot[dot.symbols == 'Cl']
    d = np.linalg.norm(chlorine.positions[:, None] - lead.positions[None], axis=-1).min(axis=1)
    assert d == pytest.approx(5.936 / 2 + dots._length('Cl', 'H') - dots._length('S', 'H'), abs=0.12)


def test_ligands_are_spread_evenly():
    """Point charges have found their lowest energy when no exchange with an empty seat lowers it; around an inversion centre they carry no dipole."""
    dot = dots.build(PBS, width=14.0, centre=named(PBS, 'on S'))
    q = np.array([{'Pb': 2, 'S': -2, 'Cl': -1, 'H': 1}[e] for e in dot.get_chemical_symbols()])
    assert np.abs(q @ dot.positions).max() < 1e-6


# ---------------------------------------------------------------- films
def gaps(film, reach=2):
    """Space between the atoms of a dot and those of its copies, in the plane and above."""
    r = T.vdw(film.get_chemical_symbols())
    out = []
    for n in itertools.product(range(-reach, reach + 1), repeat=3):
        if any(n):
            d = np.linalg.norm(
                film.positions[:, None] - film.positions[None] - np.array(n) @ film.cell[:], axis=-1
            )
            out.append((d - r[:, None] - r[None]).min())
    return min(out)


@pytest.mark.parametrize('film', ['square', 'hexagonal', 'solid'])
@pytest.mark.parametrize('space', [0.0, 2.5])
def test_dots_of_a_film_stand_as_far_apart_as_asked(film, space):
    for at, kw in ((SI, {'width': 11.0}), (PBS, {'width': 12.0, 'shape': 'cube', 'turn': 20.0})):
        dot = dots.build(at, film=film, space=space, vacuum=12.0, **kw)
        assert gaps(dot) == pytest.approx(space, abs=2e-3)
        a, b, c, *angles = dot.cell.cellpar()
        assert a == pytest.approx(b) and a == pytest.approx(dot.info['period'])
        assert angles == pytest.approx([90, 90, 120 if film == 'hexagonal' else 90])
        assert S.vacuum_axis(dot) == (None if film == 'solid' else 2)


def test_a_film_can_lie_on_any_face():
    """An octahedron on one of its faces is flat below; turned by 60 degrees about a threefold axis with inversion it is the same again."""
    dot = dots.build(PBS, 'octahedron', 16.0, film='hexagonal', up=(1, 1, 1))
    z = dot.positions[:, 2]
    assert (z < z.min() + 0.1).sum() >= 6
    assert np.linalg.det(dot.cell[:]) > 0
    d = lambda a: np.sort(a.get_all_distances().ravel())  # noqa: E731
    assert d(dot) == pytest.approx(d(dots.build(PBS, 'octahedron', 16.0)), abs=1e-6)


def test_dots_that_share_one_crystal():
    """Cubes three cells apart: narrow ones stand alone, wide ones are joined by bonds as long as those inside, and every atom is on a place of the crystal."""
    alone, joined = (dots.build(PBS, 'sphere', w, film='square', cells=3) for w in (14.0, 17.0))
    assert set(S.bonded_units(alone)) == {0} and set(S.bonded_units(joined)) == {2}
    for dot in (alone, joined):
        assert dot.cell.lengths()[:2] == pytest.approx(3 * 5.936)
        i, j, d = S.neighbours(dot)
        assert np.linalg.norm(d, axis=1) == pytest.approx(5.936 / 2, abs=1e-6)
    grid = (joined.positions - joined.positions[0]) / (5.936 / 2)
    assert np.abs(grid - np.rint(grid)).max() < 1e-6


def test_what_cannot_be_built_is_refused():
    with pytest.raises(S.StructureError, match='wider'):
        dots.build(SI, width=3.0)
    with pytest.raises(S.StructureError, match='smaller'):
        dots.build(SI, width=40.0)
    with pytest.raises(S.StructureError, match='arrangement'):
        dots.build(SI, film='round')
    with pytest.raises(S.StructureError, match='rectangular'):
        dots.build(CDSE, film='square', cells=3)
