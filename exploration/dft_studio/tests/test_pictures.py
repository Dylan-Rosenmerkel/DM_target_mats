"""Drawings in the lists: crystals from the library and the small curve of each finished run."""

import numpy as np
import pytest
from ase.spacegroup import crystal

from studio import library, pictures, run_list
from studio import structures as S


def pairs(at):
    """{(element, element): bonds drawn}"""
    v = S.view(at)
    out = {}
    for i, j in v['bonds']:
        k = tuple(sorted((v['atoms'][i][0], v['atoms'][j][0])))
        out[k] = out.get(k, 0) + 1
    return out


def test_every_material_can_be_drawn():
    ids = [r['id'] for r in library.everything()]
    got = {}
    for i in range(0, len(ids), 400):
        got.update(pictures.many(ids[i : i + 400]))
    assert set(got) == set(ids)
    for i, p in got.items():
        a = np.array(p['a']).reshape(-1, 4)
        assert len(a) and a[:, 2].min() >= 0 and a[:, 2].max() <= 9 and a[:, 3].max() < len(p['e']), i
        assert (np.diff(a[:, 2]) >= 0).all(), f'{i}: not sorted from back to front'
        assert a[:, 0].min() >= 0 and a[:, 0].max() <= p['w'] + 1 and a[:, 1].max() <= p['h'] + 1, i
        assert not p['b'] or max(p['b']) < len(a), i


def test_unknown_materials_are_left_out():
    assert list(pictures.many(['cur-Si-diamond', 'cur-nothing', 'job:nothing'])) == ['cur-Si-diamond']


def test_distances_in_a_picture_are_projected_distances():
    p = pictures.many(['cur-Si-diamond'])['cur-Si-diamond']
    c = np.array(p['c']).reshape(-1, 2) * pictures.UNIT
    R = pictures._camera(5.431 * np.eye(3))
    assert np.allclose(c[4] - c[0], [5.431 * R[0, 0], -5.431 * R[1, 0]], atol=pictures.UNIT)
    assert np.allclose(R @ R.T, np.eye(3))


def test_bonds_join_cations_to_anions_only():
    sto = pairs(S.from_dict(library.get('cur-SrTiO3-perovskite')))
    assert set(sto) == {('O', 'Sr'), ('O', 'Ti')} and sto['O', 'Ti'] == 6
    assert set(pairs(S.from_dict(library.get('prj-SrSn2As2')))) == {('As', 'Sn'), ('As', 'Sr')}


def test_bonds_of_elements_and_alloys_stay():
    si = pairs(S.from_dict(library.get('cur-Si-diamond')))
    assert si == {('Si', 'Si'): 16}
    na = crystal('Na', [(0, 0, 0)], spacegroup=229, cellpar=[4.29] * 3 + [90] * 3)
    assert pairs(na)


def test_diamond_has_an_atom_at_the_corner():
    at = S.from_dict(library.get('cur-Si-diamond'))
    assert len(at) == 8 and np.allclose(at.get_scaled_positions()[0], 0)
    d = S.analyse(at)
    assert d['spacegroup'] == 227 and d['min_distance']['d'] == pytest.approx(5.431 * 3**0.5 / 4, abs=1e-3)


def test_every_example_has_a_result_picture():
    L = run_list.listing(examples=True)
    assert L
    for j in L:
        p = j['picture']
        if p is None:  # nothing to plot, such as elastic constants or a film: the list then shows the crystal
            assert j['goal'] in ('elastic', 'own_studio_crystal_at_temperature')
            continue
        if 'map' in p:
            assert min(map(min, p['map'])) == 0 and max(map(max, p['map'])) == 100
            continue
        if 'relief' in p:
            n, z = p['relief']['n'], p['relief']['z']
            assert len(z) == n * n and {'0', '9'} <= set(z) and np.linalg.det(p['relief']['cell']) > 0
            continue
        if 'gap' in p:
            assert p['gap'] > 0
            continue
        curves = [c for k in ('filled', 'empty', 'line') for c in p.get(k, [])]
        assert any(len(c) >= 4 for c in curves), j['id']
        assert all(0 <= x <= 1000 for c in curves for x in c), j['id']
