"""The 3D pictures of results: stiffness by direction, bands over a plane, surfaces of one energy, whole bonds."""

import base64
import json

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, mx2
from ase.spacegroup import crystal

from studio import analysis, stiffness, valleys
from studio import structures as S

AXES = np.array([[1, 0, 0], [1, 1, 0], [1, 1, 1]]) / np.sqrt([[1], [2], [3]])


def cubic(c11, c12, c44):
    C = np.diag([c11, c11, c11, c44, c44, c44]).astype(float)
    C[:3, :3] += c12 * (1 - np.eye(3))
    return C


def test_silicon_by_direction():
    """The measured constants of silicon (165.7, 63.9, 79.6 GPa) give the moduli that every handbook lists: 130, 169 and 188 GPa."""
    x = stiffness.along(cubic(165.7, 63.9, 79.6), 2329, AXES)
    assert x['young'] == pytest.approx([130, 169, 188], abs=0.6)
    assert 1000 / x['squeeze'] == pytest.approx([165.7 + 2 * 63.9] * 3)  # three times the bulk modulus
    assert x['shear_max'][0] == x['shear_min'][0] == pytest.approx(79.6)
    # planes (110): along [001] c44, along [1-10] (c11 - c12) / 2
    assert (x['shear_max'][1], x['shear_min'][1]) == pytest.approx((79.6, 50.9))
    assert x['fast'][0] == pytest.approx(np.sqrt(165.7e9 / 2329) / 1000)
    assert x['slow'][1] == pytest.approx(np.sqrt(50.9e9 / 2329) / 1000)


def test_sound_agrees_with_the_table_of_the_page():
    rng = np.random.default_rng(0)
    A = rng.normal(size=(6, 6))
    C = 50 * (A @ A.T + 6 * np.eye(6))
    n = np.array([0.36, 0.48, 0.8])
    x = stiffness.along(C, 5000, n[None])
    v = np.array(analysis._christoffel(C, n, 5000)) / 1000
    assert (x['slow'][0], x['fast'][0]) == pytest.approx((v.min(), v.max()))


def test_a_soft_solid_is_a_ball():
    """An isotropic body: 2 c44 = c11 - c12, and E = 9 K G / (3 K + G) everywhere."""
    x = stiffness.along(cubic(100, 40, 30), 1000, stiffness.directions())
    K, G = 60, 30
    for name, value in (
        ('young', 9 * K * G / (3 * K + G)),
        ('shear_min', G),
        ('shear_max', G),
        ('squeeze', 1000 / 3 / K),
    ):
        assert np.allclose(x[name], value), name


def test_extreme_directions_have_names():
    n = stiffness.directions()

    def young(q):
        return stiffness.along(cubic(165.7, 63.9, 79.6), 2329, q)['young']

    x = stiffness.extremes(young, n, young(n), np.eye(3))
    assert (x['low']['along'], x['high']['along']) == ('[100]', '[111]')
    assert (x['low']['value'], x['high']['value']) == pytest.approx((130, 188), abs=0.6)
    # a direction that has no simple name is given as a vector
    odd = np.array([0.36, 0.48, 0.8])
    x = stiffness.extremes(lambda q: q @ odd, n, n @ odd, np.eye(3))
    assert np.allclose([float(v) for v in x['high']['along'].strip('()').split(',')], odd, atol=0.04)


def run(tmp_path, at, grid, energy, filled, **more):
    """The folder of a finished run whose bands follow the functions energy(Cartesian momentum)."""
    k = np.stack(np.meshgrid(*[np.arange(n) / n for n in grid], indexing='ij'), -1).reshape(-1, 3)
    B = 2 * np.pi * np.linalg.inv(at.cell[:]).T
    e = np.array([energy(k, B)])
    zone = valleys.keep(k, e, filled, grid, 2)
    (tmp_path / 'job.json').write_text(json.dumps({'structure': S.to_dict(at)}))
    (tmp_path / 'results.json').write_text(json.dumps({'zone': zone, **more}))
    return str(tmp_path)


def cosines(k, B):
    """One filled band below, one empty band above, both with their edge at the centre: E = -+ (1 + sum(1 - cos k_i a))."""
    x = (1 - np.cos(2 * np.pi * k)).sum(1)
    return np.stack([-0.5 - x, 0.5 + x], 1)


def unpack(q, *shape):
    return np.frombuffer(base64.b64decode(q['data']), '<i2').reshape(-1, *shape) / 32767 * q['top']


def test_landscape_shows_the_bands_themselves(tmp_path):
    a = 4.0
    d = run(tmp_path, Atoms('Po', cell=[a] * 3, pbc=True), (12, 12, 12), cosines, [1])
    for axis, at in (('z', 0), ('x', 0.5)):
        x = valleys.landscape(d, axis, at)
        K = unpack(x['k'], 3)
        assert x['axis'] == axis and np.allclose(K[:, 'xyz'.index(axis)], at * np.pi / a, atol=1e-4)
        assert np.abs(K).max() <= np.pi / a + 1e-3
        want = 1 + (1 - np.cos(K * a)).sum(1)  # from the highest filled state, at -0.5
        low, high = x['bands']
        assert low['filled'] and not high['filled']
        assert np.allclose(unpack(high['e']), want, atol=0.02)
        assert np.allclose(unpack(low['e']), 1 - want, atol=0.02)
        assert np.allclose(unpack(high['g'], 3), a * np.sin(K * a), atol=0.25)
        # the triangles cover the square cut of the zone once
        T = K.reshape(-1, 3, 3)
        area = np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1).sum() / 2
        assert area == pytest.approx((2 * np.pi / a) ** 2, rel=1e-3)


def test_pockets_are_the_balls_of_a_parabola(tmp_path):
    """Close to the edge E = (k a)^2 / 2, so 0.1 eV lies on a ball of radius sqrt(0.2) / a."""
    a = 4.0
    d = run(tmp_path, Atoms('Po', cell=[a] * 3, pbc=True), (16, 16, 16), cosines, [1])
    x = valleys.pockets(d, 0.1)
    assert [s['filled'] for s in x['sheets']] == [True, False] and x['gap'] == pytest.approx(1)
    for s in x['sheets']:
        r = np.linalg.norm(
            np.frombuffer(base64.b64decode(s['pos']), '<i2').reshape(-1, 3) / 32767 * x['size'], axis=1
        )
        assert r == pytest.approx(np.sqrt(0.2) / a, rel=0.06)
    with pytest.raises(ValueError, match='between'):
        valleys.pockets(d, 0)


def test_the_plane_that_is_shown_first_holds_the_band_edges(tmp_path):
    """The filled band has its top at the centre, the empty one its bottom on the diagonal between y and z: only the plane x = 0 holds both."""
    z = valleys.zone_of(run(tmp_path, Atoms('Po', cell=[4.0] * 3, pbc=True), (12, 12, 12), cosines, [1]))
    k = np.stack(np.meshgrid(*[np.arange(n) / n for n in z.n], indexing='ij'), -1)
    valley = 1 + (1 - np.cos(2 * np.pi * (k - [0, 0.25, 0.25]))).sum(-1)
    z.dense = [np.stack([z.dense[0][..., 0], valley], -1)]
    assert valleys.best_plane(z) == 'x'


def test_a_layer_has_one_plane(tmp_path):
    at = mx2('MoS2', vacuum=8)
    at.pbc = True
    x = valleys.landscape(run(tmp_path, at, (9, 9, 1), cosines, [1]))
    assert x['axes'] == ['z'] and len(x['outline']) == 6 and set(x['points']) >= {'G', 'K', 'M'}


def test_what_is_kept():
    e = np.zeros((1, 4, 14)) + np.arange(14)
    k = np.zeros((4, 3))
    z = valleys.keep(k, e, [6], (4, 1, 1), 2)
    assert z['first'] == 2 and np.shape(z['e']) == (1, 4, 8) and z['e'][0][0][3] == 0
    assert valleys.keep(k, e, [14], (4, 1, 1), 2) is None and valleys.keep(k, e, None, (4, 1, 1), 2) is None
    assert valleys.count(e, 12, 0, 2) == [6] and valleys.count(e, 13, 0, 2) is None
    assert valleys.count(np.concatenate([e, e + 1]), 11, 5.5, 1) == [6, 5]


def names(v, i):
    """Element and distance of everything bound to atom i of a drawing."""
    X = np.array([a[1:] for a in v['atoms']])
    out = [
        (v['atoms'][b if a == i else a][0], np.linalg.norm(X[a] - X[b])) for a, b in v['bonds'] if i in (a, b)
    ]
    return out + [(v['atoms'][j][0], np.linalg.norm(X[i] - p)) for n, j, *p, _ in v['near'] if n == i]


def test_every_metal_atom_shows_all_its_neighbours():
    layers = crystal(
        ['Mo', 'S'],
        [(1 / 3, 2 / 3, 0.25), (1 / 3, 2 / 3, 0.621)],
        spacegroup=194,
        cellpar=[3.16, 3.16, 12.29, 90, 90, 120],
    )
    rutile = crystal(
        ['Ti', 'O'], [(0, 0, 0), (0.305, 0.305, 0)], spacegroup=136, cellpar=[4.59, 4.59, 2.96, 90, 90, 90]
    )
    salt = bulk('NaCl', 'rocksalt', a=5.64, cubic=True)
    for at, metal, partner, number in (
        (layers, 'Mo', 'S', 6),
        (rutile, 'Ti', 'O', 6),
        (salt, 'Na', 'Cl', 6),
        (bulk('GaAs', 'zincblende', a=5.65), 'Ga', 'As', 4),
    ):
        v = S.view(at)
        for i, a in enumerate(v['atoms']):
            if a[0] == metal:
                near = names(v, i)
                assert len(near) == number and {e for e, _ in near} == {partner}, (metal, i, near)


@pytest.mark.parametrize(
    'at, number',
    [(bulk('Si'), 4), (bulk('Si', cubic=True), 4), (bulk('Cu'), 12), (bulk('NaCl', 'rocksalt', a=5.64), 6)],
)
def test_no_bond_to_the_next_cell_is_forgotten(at, number):
    v = S.view(at)
    for i in range(len(v['atoms'])):
        inside = sum(i in b for b in v['bonds'])
        assert inside + sum(q[0] == i for q in v['near'] + v['links']) == number


def test_elements_and_molecules_get_no_extra_atoms():
    assert S.view(bulk('Si', cubic=True))['near'] == [] and S.view(bulk('Cu', cubic=True))['near'] == []
    water = Atoms('OH2', [(0, 0, 0), (0.76, 0.59, 0), (-0.76, 0.59, 0)], cell=[8] * 3)
    assert S.view(water)['near'] == []
