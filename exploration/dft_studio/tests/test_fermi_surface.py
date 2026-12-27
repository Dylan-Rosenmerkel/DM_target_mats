"""The Fermi surface against free electrons, for which everything is known, and against models whose shape is known."""

import json

import numpy as np
import pytest

from studio import fermi_surface as F
from studio import run_pages
from studio.engines import gpaw_pieces

FREE = 3.80998212  # hbar^2 / 2 m_e, eV A^2
A = 4.05


def mesh(n):
    return np.stack(np.meshgrid(*[np.arange(v) / v for v in n], indexing='ij'), -1).reshape(-1, 3)


def free(cell, electrons, n=24):
    """(k, energies, Fermi level) of free electrons in a crystal cell."""
    B = 2 * np.pi * np.linalg.inv(cell).T
    G = mesh((5, 5, 5)) * 5 - 2
    k = mesh((n, n, n))
    e = np.sort(FREE * (((k[:, None] + G[None]) @ B) ** 2).sum(2), axis=1)[:, :5]
    kf = (3 * np.pi**2 * electrons / abs(np.linalg.det(cell))) ** (1 / 3)
    return k, e[None], FREE * kf**2, kf


@pytest.mark.parametrize('n, error', [(12, 0.06), (24, 0.01)])
def test_one_free_electron_is_a_sphere(n, error):
    cell = np.array([[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]) * A
    k, e, ef, kf = free(cell, 1, n)
    x = F.compute(cell, [['Al', 0, 0, 0]], F.keep(k, e, ef, (n, n, n), 2, 1))
    assert abs(x['shift']) < 2 * error  # eV, of 5.6
    assert x['dos'] == pytest.approx(1.5 / ef, rel=error)
    assert x['speed'] == pytest.approx(2 * FREE * kf / F.HBAR * 1e-10, rel=error)
    # the plasma frequency of free electrons, whatever the lattice: e^2 n / (eps0 m)
    want = F.COULOMB * 2 * FREE / abs(np.linalg.det(cell))
    assert np.diag(x['plasma']) == pytest.approx(np.full(3, want), rel=error)
    assert np.abs(x['plasma'] - np.diag(np.diag(x['plasma']))).max() < 1e-3 * want
    (s,) = x['sheets']
    r = np.linalg.norm(s['pos'], axis=2)
    assert s['kind'] == 'electrons' and np.abs(r / kf - 1).max() < error
    out = np.einsum('tcx,tcx->tc', s['pos'], s['v'])  # the speed points outwards
    assert (out > 0).all()


def test_the_picture_fills_the_zone_and_nothing_outside():
    """Two s-like bands of a face-centred cubic crystal: the surface in the picture has the area found by integration."""
    cell = np.array([[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]) * A
    k, e, ef, _ = free(cell, 3)
    x = F.compute(cell, [['Al', 0, 0, 0]], F.keep(k, e, ef, (24, 24, 24), 2, 3))
    n, d = F.zone(2 * np.pi * np.linalg.inv(cell).T)
    assert len(d) == 14  # the truncated octahedron
    # Second and third zone of free electrons: a ball of empty states and the 'monster'
    assert [s['kind'] for s in x['sheets'][:2]] == [
        'holes',
        'open',
    ]
    for s in x['sheets']:
        P = s['pos']
        area = np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1).sum() / 2
        assert area == pytest.approx(s['area'], rel=1e-3)
        assert (d + 1e-6 >= P @ n.T).all()


def wave(k, *axes):
    return -sum(np.cos(2 * np.pi * k[:, a]) for a in axes)


@pytest.mark.parametrize(
    'axes, level, reach, kind',
    [
        ((0, 1, 2), -2.0, (0, 3), 'electrons'),  # a ball around the centre
        ((0, 1, 2), 2.0, (3, 0), 'holes'),  # a ball around the corner
        ((0, 1, 2), 0.0, (3, 3), 'open'),  # half filled
        ((0, 1), -1.0, (1, 3), 'electrons'),  # a cylinder: no motion along the third axis
        ((2,), 0.0, (2, 2), 'open'),  # chains: two flat sheets
    ],
)
def test_kinds_of_sheets(axes, level, reach, kind):
    n = (20, 20, 20)
    e = wave(mesh(n), *axes).reshape(n) - level
    assert (F.reach(e < 0), F.reach(e >= 0)) == reach and F.kind(e) == kind


def test_one_direction_without_motion():
    """A cylinder in a tetragonal crystal carries no current along its axis; one spin at a time gives half of everything."""
    n = (24, 24, 24)
    k = mesh(n)
    e = wave(k, 0, 1)[None, :, None]
    cell, atoms = np.diag([4.0, 4.0, 6.0]), [['Po', 0, 0, 0]]
    holds = 2 * (e < -1).mean()
    both = F.compute(cell, atoms, F.keep(k, e, -1.0, n, 2, holds))
    P = np.diag(both['plasma'])
    assert P[2] < 1e-6 * P[0] and P[0] == pytest.approx(P[1])
    half = F.compute(cell, atoms, F.keep(k, np.concatenate([e, e]), [-1.0, -1.0], n, 1, holds))
    assert half['dos'] == pytest.approx(both['dos']) and [s['spin'] for s in half['sheets']] == [0, 1]
    assert half['shift'] == pytest.approx(both['shift'])


def test_the_level_is_found_again():
    """A run whose Fermi level is off by 0.2 eV gives the same surface."""
    cell = np.array([[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]) * A
    k, e, ef, _ = free(cell, 3)
    a, b = (
        F.compute(cell, [['Al', 0, 0, 0]], F.keep(k, e, ef + d, (24, 24, 24), 2, 3), picture=False)
        for d in (0, 0.2)
    )
    assert a['shift'] - b['shift'] == pytest.approx(0.2, abs=1e-3)
    assert a['dos'] == pytest.approx(b['dos'], rel=0.01)
    enclosed = 2 * (b['sheets'][0]['band'] + sum(s['filled'] for s in b['sheets']))
    assert enclosed == pytest.approx(3, abs=1e-3)


def test_an_insulator_has_none():
    k = mesh((4, 4, 4))
    e = np.stack([wave(k, 0) - 5, wave(k, 0) + 5], 1)[None]
    assert F.keep(k, e, 0.0, (4, 4, 4), 2, 2) is None


def test_the_script_keeps_the_same_numbers():
    """calc.py runs without Studio, so it has its own copy of keep()."""
    space = {'np': np, 'KPTS': (6, 6, 6)}
    exec(gpaw_pieces.FERMI, space)  # noqa: S102
    k = mesh((6, 6, 6))
    e = np.stack([wave(k, 0, 1, 2) + 4 * i for i in range(4)], 1)[None]
    a, b = space['near_fermi'](e, k, 4.5, 3, 2), F.keep(k, e, 4.5, (6, 6, 6), 2, 3)
    assert json.loads(json.dumps(a)) == json.loads(json.dumps(b)) and a['first'] == 1


def test_an_example_has_the_known_surface():
    """MgB2: two hole-like cylinders and two networks. Plasma frequency along the layers and across them in local-density calculations: about
    7 eV for both (Mazin and Antropov, Physica C 385, 49 (2003))."""
    d = run_pages.results('example-MgB2-tc')
    x = d['extra']['fermi']
    assert [s['kind'] for s in x['sheets']] == ['holes', 'holes', 'electrons']
    assert x['plasma_eV'] == pytest.approx([7.1, 7.1, 6.8], abs=0.3)
    assert abs(x['shift']) < 0.05
    assert 'fermi_surface' in d['tables']


def test_file_for_other_programs():
    d = run_pages.results('example-MgB2-tc')
    L = F.bxsf(d['job'], d['results']).split('\n')
    i = next(i for i, l in enumerate(L) if 'BEGIN_BANDGRID_3D' in l)
    bands, shape = int(L[i + 1]), [int(v) for v in L[i + 2].split()]
    values = sum(len(l.split()) for l in L[i + 7 :] if l.strip() and 'BAND' not in l)
    assert bands == 3 and values == bands * np.prod(shape)
