"""Faces of a crystal: which ones are chosen, where the crystal is cut, the energy of a surface, and the body built from the energies."""

import json
import math

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.calculators.emt import EMT

from studio import advisor, analysis, builders, estimates, facets, library, pictures, support, workflow
from studio import structures as S


def crystal(name):
    return S.primitive(S.from_dict(library.get(name)))


COPPER, MAGNESIA = crystal('cur-Cu-fcc'), crystal('cur-MgO-rocksalt')
RUTILE, GALLIUM = crystal('cur-TiO2-rutile'), crystal('cur-GaN-wurtzite')


# ---------------------------------------------------------------- which faces
def test_close_packed_faces_come_first():
    names = {
        k: [facets.label(x['hkl']) for x in facets.planes(crystal(k), 3)]
        for k in ('cur-Cu-fcc', 'cur-Fe-bcc')
    }
    assert names == {'cur-Cu-fcc': ['(111)', '(100)', '(110)'], 'cur-Fe-bcc': ['(110)', '(100)', '(211)']}
    fcc = facets.planes(COPPER, 3)
    a = S.conventional(COPPER).cell.lengths()[0]
    assert [x['spacing'] for x in fcc] == pytest.approx([a / 3**0.5, a / 2, a / 8**0.5])
    assert [len(x['family']) for x in fcc] == [8, 6, 12]


def test_spacing_times_area_is_the_volume_of_the_cell():
    for at in (COPPER, RUTILE, GALLIUM):
        for x in facets.planes(at, 5):
            u = S.oriented(at, x['hkl'], tilted=True)
            assert np.linalg.norm(np.cross(*u.cell[:2])) * x['spacing'] == pytest.approx(
                at.get_volume(), rel=1e-6
            )


def test_charged_faces_are_left_out_unless_the_crystal_has_no_centre():
    assert '(111)' not in [facets.label(x['hkl']) for x in facets.planes(MAGNESIA, 5)]
    assert facets.polar(S.slab(MAGNESIA, (1, 1, 1), 10, 10)) and not facets.polar(
        S.slab(MAGNESIA, (1, 0, 0), 10, 10)
    )
    # polar, and yet the face that these crystals show
    assert facets.label(facets.planes(GALLIUM, 3)[0]['hkl']) == '(001)'
    assert facets.polar(S.slab(COPPER, (1, 1, 1), 10, 10)) is False
    assert facets.polar(S.slab(crystal('cur-SrTiO3-perovskite'), (1, 0, 0), 10, 10)) is None


def test_the_faces_always_close_a_body():
    flat = Atoms(
        'Si2',
        cell=[[3, 0, 0], [0.4, 3.3, 0], [0.7, 0.3, 14]],
        scaled_positions=[(0, 0, 0), (0.31, 0.42, 0.2)],
        pbc=True,
    )
    faces = facets.planes(flat, 1)
    assert len(faces) > 1
    assert facets.shape(flat, [dict(x, gamma=1) for x in faces])


def test_miller_indices_as_people_write_them():
    assert facets.read('111 100 1-10') == [(1, 1, 1), (1, 0, 0), (1, -1, 0)]
    assert facets.read('(1 1 1), (2, 0, 0); (1 −1 0)') == [(1, 1, 1), (1, 0, 0), (1, -1, 0)]
    assert facets.read('10-10, 0001') == [(1, 0, 0), (0, 0, 1)]
    assert facets.read('') == facets.read(None) == []
    for wrong in ('11', 'top', '000', '1 1 1', '1.5 0 0'):
        with pytest.raises(ValueError, match='not a face'):
            facets.read(wrong)


def test_faces_equal_by_symmetry_are_computed_once():
    assert len(facets.planes(COPPER, asked=facets.read('100 010 00-1 111'))) == 2


# ---------------------------------------------------------------- where the crystal is cut
def test_rutile_ends_in_oxygen():
    best = S.cuts(S.oriented(RUTILE, (1, 1, 0), tilted=True))[0]
    assert best['even'] and best['ends'] == ['O', 'O']
    slab = S.slab(RUTILE, (1, 1, 0), 10, 10)
    order = np.argsort(slab.positions[:, 2])
    assert slab.symbols[order[0]] == slab.symbols[order[-1]] == 'O'
    assert (slab.numbers == 8).sum() == 2 * (slab.numbers == 22).sum()  # whole cells of the crystal


@pytest.mark.parametrize(
    'name, hkl',
    [('cur-Si-diamond', (1, 1, 1)), ('cur-GaN-wurtzite', (0, 0, 1)), ('cur-TiO2-rutile', (1, 1, 0))],
)
def test_what_is_called_even_has_two_equal_sides(name, hkl):
    import spglib

    at = crystal(name)
    for n, way in enumerate(S.cuts(S.oriented(at, hkl, tilted=True))):
        s = S.slab(at, hkl, 8, 10, cut=n)
        turns = spglib.get_symmetry((s.cell[:], s.get_scaled_positions(), s.numbers), symprec=1e-3)[
            'rotations'
        ]
        assert way['even'] == any(r[2, 2] == -1 for r in turns)


def test_bonds_cut_in_silicon():
    """(111) can be cut through one bond for each atom of the plane, or through three."""
    few, many = S.cuts(S.oriented(crystal('cur-Si-diamond'), (1, 1, 1), tilted=True))
    assert many['broken'] == pytest.approx(3 * few['broken'], rel=1e-6)


@pytest.mark.parametrize(
    'name, hkl, atom, bonds',
    [('cur-MgO-rocksalt', (1, 0, 0), 'O', 1), ('cur-Li2O-fluorite', (1, 1, 1), 'Li', 1)],
)
def test_ions_of_one_kind_have_no_bonds_to_cut(name, hkl, atom, bonds):
    """Mg atoms of MgO lie near each other, but a cut opens only the bonds to oxygen: one for each atom of a (100) plane."""
    s = S.slab(crystal(name), hkl, 1, 12)
    assert s.info['open'][0].count(atom) == bonds and len(set(s.info['open'][0])) == len(s.info['open'][0])


# ---------------------------------------------------------------- the energy of a surface
def params(at, **options):
    p = advisor.advise(at, 'facets', 'quick')['params']
    return {**p, 'options': options}


def test_energy_does_not_depend_on_the_thickness():
    """With forces that end after a few neighbours a slab costs its two surfaces and nothing else, however thick it is."""
    got = {}
    for thickness in (12, 20):
        for x in facets.plan(S.to_dict(COPPER), params(COPPER, faces='111 100 110', thickness=thickness)):
            energy = []
            for part in ('bulk', 'slab'):
                at = S.from_dict(x[part])
                at.calc = EMT()
                energy.append(at.get_potential_energy())
            got.setdefault(x['name'], []).append((energy[1] - x['cells'] * energy[0]) / (2 * x['area']))
    for a, b in got.values():
        assert a == pytest.approx(b, abs=1e-6) and a > 0
    assert got['(111)'][0] < got['(100)'][0] < got['(110)'][0]


def test_slab_and_bulk_share_their_points_in_the_plane():
    for x in facets.plan(S.to_dict(RUTILE), params(RUTILE)):
        assert x['kslab'] == [*x['kbulk'][:2], 1]
        assert np.allclose(np.array(x['slab']['cell'])[:2], np.array(x['bulk']['cell'])[:2])
        assert len(x['slab']['atoms']) == x['cells'] * len(x['bulk']['atoms'])


# ---------------------------------------------------------------- the body
def cube(g100, g111):
    a = [
        dict(facets.planes(COPPER, asked=[h])[0], gamma=g) for h, g in (((1, 0, 0), g100), ((1, 1, 1), g111))
    ]
    return facets.shape(COPPER, a)


def test_a_cube_and_an_octahedron():
    b = cube(1.0, 2.0)  # the corner of a cube lies at 3^0.5, nearer than the planes of the second kind
    assert b['share'] == pytest.approx([1, 0]) and len(b['polygons']) == 6
    assert (b['area'], b['volume']) == pytest.approx((24 / 3, 8 / 3**1.5)) and b['mean'] == pytest.approx(1)
    b = cube(2.0, 1.0)
    assert b['share'] == pytest.approx([0, 1]) and len(b['polygons']) == 8


def test_a_cut_cube():
    """Planes (111) at the distance d cut pyramids with three right angles from the corners of a cube: edge x = 3 - 3^0.5 d."""
    d = 1.5
    x = 3 - 3**0.5 * d
    b = cube(1.0, d)
    corner = 3**0.5 / 4 * (x * 2**0.5) ** 2
    side = 4 - 4 * x**2 / 2
    size = math.sqrt(2 + (1 - x) ** 2)
    assert b['area'] * size**2 == pytest.approx(6 * side + 8 * corner)
    assert b['volume'] * size**3 == pytest.approx(8 - 8 * x**3 / 6)
    assert b['share'][1] == pytest.approx(8 * corner / (6 * side + 8 * corner))
    assert max(np.linalg.norm(c) for p in b['polygons'] for c in p['corners']) == pytest.approx(1)


def test_corners_run_around_their_face():
    for p in cube(1.0, 1.2)['polygons']:
        P = np.array(p['corners'])
        assert np.allclose(
            np.cross(P[1] - P[0], P[2] - P[1]) @ p['normal'],
            np.linalg.norm(np.cross(P[1] - P[0], P[2] - P[1])),
        )


def test_two_parallel_faces_close_nothing():
    x = dict(facets.planes(GALLIUM, asked=[(0, 0, 1)])[0], gamma=1.0)
    assert facets.shape(GALLIUM, [x]) is None
    assert facets.shape(COPPER, [dict(facets.planes(COPPER, 1)[0], gamma=-1.0)]) is None


# ---------------------------------------------------------------- a run
def made(at, energies, **more):
    """A run with these surface energies (J/m^2)."""
    p = params(at, faces=' '.join(f'({h})' for h in energies))
    faces = []
    for x, g in zip(facets.plan(S.to_dict(at), p), energies.values()):
        faces.append(
            {
                **{k: x[k] for k in facets.FACTS},
                'name': x['name'],
                'bulk_energy': -3.0,
                'energy': -3.0 * x['cells'] + 2 * x['area'] * g / facets.JOULE,
                'unrelaxed': -3.0 * x['cells'] + 2 * x['area'] * 1.1 * g / facets.JOULE,
                'takes': 4 + g,
                'gap': {'metal': True, 'fermi': 0.0, 'gap': 0.0},
                'fmax': 0.01,
                'symbols': [a[0] for a in x['slab']['atoms']],
                'positions': S.from_dict(x['slab']).positions.tolist(),
                'cell': x['slab']['cell'],
                **more,
            }
        )
    return {'goal': 'facets', 'structure': S.to_dict(at), 'params': p}, {'faces': faces}


def test_the_page(tmp_path):
    job, r = made(COPPER, {'1 1 1': 1.3, '1 0 0': 1.45, '1 1 0': 1.6})
    extra, notes = {}, []
    page = facets.sections(job, r, extra)[0]
    assert page['items'][0]['value'] == pytest.approx(1.3)
    assert [row[0] for row in page['table']['rows']] == ['(111)', '(100)', '(110)']
    assert page['table']['rows'][0][1:4] == ['1.300', '81.1', '1.430']
    assert facets.headline(extra['facets']) == 'lowest face (111), 1.30 J/m²'
    facets.trust(extra, lambda *a: notes.append(a[1]))
    assert notes == ['Only the faces that were computed']
    assert len(pictures.run(r, extra)['line']) >= 5
    T = {}
    facets.tables(lambda *a: ','.join(map(str, a)), T, extra)
    rows = [line.split(',') for line in T['faces'].splitlines()]
    assert len(rows) == 4 and rows[1][:3] == ['1', '1', '1'] and float(rows[1][3]) == pytest.approx(1.3)
    assert int(rows[1][-1]) == len(r['faces'][0]['symbols'])


def test_warnings_of_the_page():
    job, r = made(MAGNESIA, {'1 1 1': 3.0, '1 0 0': 0.9}, fmax=0.4)
    r['faces'].append({'name': '(110)', 'failed': 'The self-consistency loop did not converge.'})
    extra, notes = {}, []
    facets.sections(job, r, extra)
    facets.trust(extra, lambda kind, title, *a: notes.append(title))
    assert {'Faces with two different sides', 'Atoms at rest', 'Missing faces'} <= set(notes)


@pytest.mark.parametrize(
    'at, rebuild',
    [
        (bulk('Si', a=5.43), True),
        (bulk('GaAs', 'zincblende', a=5.65), True),
        (MAGNESIA, False),
        (COPPER, False),
    ],
)
def test_faces_that_rebuild(at, rebuild):
    """The dimers of silicon (100) and the like need a wider cell than the smallest one."""
    job, r = made(at, {'1 1 1': 1.6, '1 0 0': 2.1, '1 1 0': 1.8})
    extra, notes = {}, []
    facets.sections(job, r, extra)
    facets.trust(extra, lambda kind, title, *a: notes.append((kind, title)))
    assert (('warn', 'Faces that rebuild') in notes) == rebuild


def test_layers_that_moved(tmp_path):
    job, r = made(COPPER, {'1 0 0': 1.45})
    z = np.array(r['faces'][0]['positions'])[:, 2]
    top = z > z.max() - 0.1
    r['faces'][0]['positions'] = [
        [x, y, h - 0.05 * t] for (x, y, h), t in zip(r['faces'][0]['positions'], top)
    ]
    for name, x in (('job.json', job), ('results.json', r)):
        (tmp_path / name).write_text(json.dumps(x))
    d = facets.face(str(tmp_path), 0)
    a = S.conventional(COPPER).cell.lengths()[0]
    assert d['moves'][0] == pytest.approx(-100 * 0.05 / (a / 2), abs=0.01) and d['moves'][1] == pytest.approx(
        0, abs=1e-6
    )
    assert len(d['view']['atoms']) > 30


@pytest.mark.parametrize('at', [COPPER, MAGNESIA, RUTILE, GALLIUM])
def test_the_piece_shown_is_square_and_complete(at):
    for x in facets.plan(S.to_dict(at), params(at)):
        slab = S.from_dict(x['slab'])
        b = facets.block(slab, 20)
        assert np.abs(b.positions[:, :2]).max() < 10.02
        # as many atoms per area as in the slab, up to the rim, and every layer at its height
        per_area = len(slab) / np.linalg.norm(np.cross(slab.cell[0], slab.cell[1]))
        assert len(b) / 400 == pytest.approx(per_area, rel=0.25)
        assert set(np.round(b.positions[:, 2], 3)) == set(np.round(slab.positions[:, 2], 3))
        near = [
            np.sort(y.get_all_distances(mic=y.pbc.all())[np.triu_indices(len(y), 1)])[0]
            for y in (b, slab.repeat((3, 3, 1)))
        ]
        assert near[0] == pytest.approx(near[1], abs=1e-6)


# ---------------------------------------------------------------- the question
def test_what_is_refused():
    p = params(COPPER)
    layer = S.from_dict(library.get('cur-BN-hbn')).repeat((1, 1, 1))
    layer.cell[2] = [0, 0, 25]
    layer = layer[[i for i in range(len(layer)) if layer.positions[i, 2] < 3]]

    def said(at, q):
        return ' '.join(x['text'] for x in advisor.validate(at, q, 'facets') if x['level'] == 'error')

    assert not said(COPPER, p)
    assert 'not a face' in said(COPPER, {**p, 'options': {'faces': 'top'}})
    assert 'thick' in said(COPPER, {**p, 'options': {'thickness': 200}})
    assert 'edges instead' in said(layer, p)
    assert support.refusal({'name': 'TB09', 'id': 'TB09', 'no_energy': True}, 'gpaw', 'facets')


@pytest.mark.parametrize('engine', ['gpaw', 'qe'])
def test_inputs(engine):
    p = dict(params(GALLIUM, faces='001 100'), engine=engine)
    job, b = workflow.prepare({'goal': 'facets', 'structure': S.to_dict(GALLIUM), 'params': p})
    assert [o['name'] for o in workflow.orders(job)] == ['(001)', '(100)']
    assert estimates.estimate(job, 1)['seconds'] > 10
    if engine == 'gpaw':
        text = b['files']['calc.py']
        compile(text, 'calc.py', 'exec')
        assert "'dipolelayer': 'xy'" in text and 'Downhill' in text
    else:
        polar, plain = b['files']['slab_1.in'], b['files']['slab_2.in']
        assert 'dipfield' in polar and 'dipfield' not in plain
        assert [s['name'] for s in b['steps']][:3] == ['bulk_1', 'slab_1', 'slab_1_v']


# ---------------------------------------------------------------- the surface energy that a run of a single slab gives as well
def energy(d):
    at = S.from_dict(d)
    at.calc = EMT()
    return at.get_potential_energy()


@pytest.mark.parametrize(('hkl', 'measure'), [((1, 1, 1), 3), ((1, 0, 0), 5), ((1, 1, 0), 7)])
def test_price_of_one_slab(hkl, measure):
    """The same energy as from the difference between a thick and a thin slab, which needs no crystal inside."""
    at = S.primitive(S.from_dict(library.get('cur-Al-fcc')))

    def run(thickness):
        s, extra, _ = builders.surface(at, hkl, thickness, 14)
        job = {'structure': S.to_dict(s), 'extra': extra}
        return job, {
            'energy_eV': energy(job['structure']),
            'bulk': {'energy': energy(extra['bulk_reference'])},
        }

    thin, thick = run(10), run(30)
    n = [len(j['structure']['atoms']) for j, _ in (thin, thick)]
    each = (thick[1]['energy_eV'] - thin[1]['energy_eV']) / (n[1] - n[0])
    area = np.linalg.norm(np.cross(*np.array(thin[0]['structure']['cell'])[:2]))
    assert n[0] >= measure
    assert facets.price(*thin) == pytest.approx((thin[1]['energy_eV'] - n[0] * each) / (2 * area), abs=2e-4)


def test_no_price_with_hydrogen_or_without_the_crystal():
    at = S.primitive(S.from_dict(library.get('cur-Si-diamond')))
    for cap in (True, 'below'):
        s, extra, _ = builders.surface(at, (1, 1, 1), 8, 12, cap)
        assert extra['info']['even'] is (cap is True)
        assert (
            facets.price(
                {'structure': S.to_dict(s), 'extra': extra}, {'energy_eV': -1.0, 'bulk': {'energy': -1.0}}
            )
            is None
        )
    s, extra, _ = builders.surface(at, (1, 1, 1), 8, 12, False)
    job = {'structure': S.to_dict(s), 'extra': extra}
    # A run from before the energy was kept
    assert facets.price(job, {'energy_eV': -1.0, 'bulk': {'gap': 0.6}}) is None
    assert facets.price(job, {'energy_eV': -1.0, 'bulk': {'energy': -1.0}}) is not None


@pytest.mark.parametrize('engine', ['gpaw', 'qe'])
def test_two_different_sides_get_a_dipole_layer(engine):

    at = S.primitive(S.from_dict(library.get('cur-Si-diamond')))
    for cap, even in ((True, True), ('below', False)):
        s, extra, k = builders.surface(at, (1, 1, 1), 8, 12, cap)
        p = advisor.advise(s, 'slab', 'quick')['params']
        p.update(engine=engine, kpts=k, ecut=800 if engine == 'qe' else p['ecut'])
        _, b = workflow.prepare({'goal': 'slab', 'structure': S.to_dict(s), 'extra': extra, 'params': p})
        text = b['files']['calc.py' if engine == 'gpaw' else 'cell.in']
        assert ("'dipolelayer': 'xy'" in text or 'dipfield = .true.' in text) is not even


def test_levels_of_a_slab_with_two_sides():
    """Two vacuum levels, 5 eV above the Fermi level on the upper side and 4 eV below: each side has its own work function."""
    z = np.arange(0, 30, 0.1)
    v = np.where(z < 10, 4.0, np.where(z > 20, 5.0, -8.0))
    r = {
        'profile': {
            'z': z.tolist(),
            'v': v.tolist(),
            'atoms_z': [10.5, 15, 19.5],
            'period': 2.0,
            'even': False,
        },
        'gap': {'metal': True, 'fermi': 0.0},
        'bulk': {'metal': True, 'fermi': 0.0, 'vbm_rel': 8.0, 'cbm_rel': 8.0},
    }
    x = analysis.slab(r)
    assert (x['work_function'], x['below'], x['vacuum_flat']) == (5.0, 4.0, 1.0)
    r['profile']['even'] = True
    assert analysis.slab(r)['below'] is None


@pytest.mark.parametrize(
    'symbols, structure, sizes, hkl, repeat',
    [
        ('Si', 'diamond', {'a': 5.43}, (1, 1, 1), 5.43 / 3**0.5),
        ('Si', 'diamond', {'a': 5.43}, (1, 0, 0), 5.43 / 4),
        ('GaAs', 'zincblende', {'a': 5.65}, (1, 1, 1), 5.65 / 3**0.5),
        ('GaAs', 'zincblende', {'a': 5.65}, (1, 0, 0), 5.65 / 2),
        ('NaCl', 'rocksalt', {'a': 5.64}, (1, 0, 0), 5.64 / 2),
        ('ZnO', 'wurtzite', {'a': 3.25, 'c': 5.2}, (0, 0, 1), 2.6),
    ],
)
def test_planes_repeat_sooner_than_the_cell(symbols, structure, sizes, hkl, repeat):
    """Averages over planes do not see that the next plane is shifted or turned."""
    u = S.oriented(bulk(symbols, structure, **sizes), hkl, tilted=True)
    assert S.plane_repeat(u) == pytest.approx(repeat, abs=1e-3)
    # atoms of each element per height: the same after this distance
    z = u.get_scaled_positions()[:, 2] * u.cell[2, 2]
    for e in set(u.symbols):
        here = z[u.symbols == e]
        off = (here[:, None] + repeat - here + u.cell[2, 2] / 2) % u.cell[2, 2] - u.cell[2, 2] / 2
        assert np.abs(off).min(axis=1).max() < 1e-3


def test_a_thin_slab_still_has_an_inside():
    """Two double layers of silicon are thinner than the cell of the crystal along [111], over which the potential must not be averaged."""
    crystal = S.oriented(bulk('Si', 'diamond', a=5.43), (1, 1, 1), tilted=True)
    s = S.slab(bulk('Si', 'diamond', a=5.43), (1, 1, 1), 7, 15)
    assert s.info['thickness'] < crystal.cell[2, 2]
    z = np.arange(0, s.cell[2, 2], 0.05)
    well = lambda x: -np.exp(-(x**2) / (2 * 0.4**2)) / (0.4 * np.sqrt(2 * np.pi))  # noqa: E731 (area 1 for every plane of atoms)
    v = 10 * sum(well(z - a) for a in s.positions[:, 2])
    r = {
        'profile': {'z': z, 'v': v, 'atoms_z': s.positions[:, 2], 'period': crystal.cell[2, 2]},
        'bulk': {'metal': False, 'gap': 1.0, 'vbm_rel': 2.0},
        'gap': {'fermi': -3.0},
    }
    inside = -10 * 2 / (5.43 / 3**0.5)  # two atoms for each step of the planes
    x = analysis.slab(r, S.to_dict(crystal))
    assert x['interior'] == pytest.approx(inside, abs=0.02) and x['interior_flat'] < 0.05
    assert x['IP'] == pytest.approx(-inside - 2.0, abs=0.02)
    assert abs(analysis.slab(r)['interior'] - inside) > 1
