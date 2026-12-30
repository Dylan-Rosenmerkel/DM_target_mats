"""The topological class of the filled bands: following the centres of the Wannier functions, on models with known answers, and the way through the built-in
engine, on cells whose class is that of separate atoms. Real topological crystals are in test_real_runs.py."""

import numpy as np
import pseudo_files
import pytest
from ase.build import bulk
from scipy.linalg import block_diag

from studio import manybody
from studio import structures as S
from studio.planewave import scf, topology, winding
from studio.planewave.calculation import Calculation
from studio.planewave.crystal import Crystal
from studio.planewave.pseudo import Pseudo
from studio.planewave.reduced import Reduced

SX, SY, SZ = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])


@pytest.mark.parametrize('place', [0.0, 0.2, 0.7])
def test_an_electron_that_sits_at_one_place(place):
    n = 11
    x, least = winding.places([np.array([[np.exp(-2j * np.pi * place / n)]])] * n)
    assert abs((x[0] - place + 0.5) % 1 - 0.5) < 1e-12 and least == pytest.approx(1)


def quantum_well(mass, mixing=0.3, speed=1.0, others=()):
    """centres() for follow() from the model of Bernevig, Hughes and Zhang for a layer, with a term that breaks the inversion. Its bands are inverted at k = 0 for
    0 < mass < 4 and at the corner for 4 < mass < 8, in units of the hopping. speed: how strongly the two kinds of bands mix away from there. others: places
    of more electrons, which nothing moves."""

    def H(k):
        x, y = 2 * np.pi * k[0], 2 * np.pi * k[1]
        own = (mass - 4 + 2 * np.cos(x) + 2 * np.cos(y)) / 2 * SZ
        up = speed * (np.sin(x) * SX + np.sin(y) * SY) + own
        down = (speed * (-np.sin(x) * SX - np.sin(y) * SY) + own).conj()
        side = mixing * np.array([[0, -1], [1, 0]])
        return np.block([[up, side], [side.conj().T, down]])

    def centres(lines, along):
        assert along in (0, 1)
        found = []
        for line in lines:
            pairs = [np.linalg.eigh(H(k)) for k in line]
            states, still = [x[:, :2] for _, x in pairs], np.exp(-2j * np.pi * np.array(others) / len(line))
            # the orbitals sit at the origin, so the states repeat with the reciprocal lattice
            links = [
                block_diag(a.conj().T @ b, np.diag(still)) for a, b in zip(states, states[1:] + states[:1])
            ]
            x, s = winding.places(links)
            found.append((x, min(e[2] - e[1] for e, _ in pairs), s))
        return zip(*found)

    return centres


@pytest.mark.parametrize(('mass', 'odd'), [(-1.5, 0), (2, 1), (6, 1), (9.5, 0)])
def test_a_quantum_well(mass, odd):
    plane = winding.follow(quantum_well(mass), 2 * np.pi * np.diag([1, 1, 0.2]), 2, 0.0, 0.2)
    assert plane['odd'] == odd and plane['gap'] > 0.1 and plane['room'] > 0.1
    assert plane['k'][0] == 0 and plane['k'][-1] == 0.5 and plane['lines'] == 32
    for x in (
        plane['centres'][0],
        plane['centres'][-1],
    ):  # time reversal: at both ends the centres come in pairs
        assert abs((x[1] - x[0] + 0.5) % 1 - 0.5) < 1e-6


@pytest.mark.parametrize('others', [(), (0.2, 0.2), (0.1, 0.1, 0.35, 0.35, 0.6, 0.6, 0.85, 0.85)])
@pytest.mark.parametrize('mass', [-0.1, 0.05])
def test_bands_that_are_inverted_in_a_small_part_of_the_zone(mass, others):
    """There the centres change places between two of the first lines, and the states between two momenta of a line. More of both are taken only there. With the
    first ones alone the inverted layers seemed ordinary, as Bi2Se3 did."""
    model = quantum_well(mass, mixing=0.02, speed=0.1, others=others)
    plane = winding.follow(model, 2 * np.pi * np.diag([1, 1, 0.2]), 2, 0.0, 0.4)
    assert plane['odd'] == (mass > 0)
    assert plane['room'] > winding.CLOSE and plane['move'] < winding.FAR
    if mass > 0:
        assert plane['lines'] > 16 and 9 < len(plane['k']) < 40


def test_the_planes_of_a_crystal_and_of_a_layer():
    assert winding.planes_of(1) == [(1, 0.0)]
    assert winding.index([{'odd': 1}], True) == [1]
    # k3 = 0 and k3 = 1/2 differ: strong; the last three are the weak indices
    assert winding.index([{'odd': x} for x in (1, 0, 1, 0)], False) == [1, 0, 1, 0]
    assert winding.index([{'odd': x} for x in (1, 1, 0, 1)], False) == [0, 1, 0, 1]


@pytest.fixture(scope='module')
def coupled(tmp_path_factory):
    return pseudo_files.write(tmp_path_factory.mktemp('files') / 'Si.upf', coupling=0.05)


def test_the_centre_is_where_the_atom_is(coupled):
    """An ion with two electrons in an s shell, anywhere in its cell."""
    place = np.array([0.31, 0.12, 0.77])
    c = Crystal(np.diag([11.0, 12.0, 13.0]), [place], [Pseudo(coupled)], 4.0, False, spinor=True, charge=2)
    r = scf.ground_state(c, (1, 1, 1), tol=1e-7)
    states = topology.Filled(Reduced(c, r['V'], 4), 2)
    for along in range(3):
        line = np.zeros((6, 3))
        line[:, along] = np.arange(6) / 6
        x, gap, least = states.line(line, along)
        assert np.abs((x - place[along] + 0.5) % 1 - 0.5).max() < 0.01 and least > 0.9 and gap > 0.05


# With a weak coupling silicon is a stack of separate bonds. With a strong one the topmost p states split so far that some of them exchange places with the
# lowest empty s state at k = 0, as in grey tin.
@pytest.mark.parametrize(('coupling', 'nu', 'z4'), [(0.05, [0, 0, 0, 0], 0), (0.4, [1, 0, 0, 0], 1)])
def test_silicon_with_a_weak_and_a_strong_coupling(coupling, nu, z4, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    file = pseudo_files.write(tmp_path / 'Si.upf', coupling=coupling)
    a = 5.43 / 2
    run = Calculation(
        a * (1 - np.eye(3)),
        [('Si', 0, 0, 0), ('Si', 0.25, 0.25, 0.25)],
        {'Si': file},
        'PBE',
        150,
        (3, 3, 3),
        smearing=0.05,
        accuracy=1e-5,
        spin_orbit=True,
    )
    run.topology(wind=True, spacing=0.3)
    t = run.results['topology']
    assert t['nu'] == t['nu_flow'] == nu and t['z4'] == z4
    assert t['nu_strength'][0] == 0 and t['nu_strength'][4] == nu[0]
    odd = {tuple(p['k']): p['odd'] for p in t['points']}
    assert min(p['pure'] for p in t['points']) > 0.9999
    assert t['direct_gap'] <= min(p['gap'] for p in t['points'])
    if nu[0]:
        assert run.metal and t['direct_gap'] < 1e-5 and t['k_direct_gap'] == [0, 0, 0] and odd[0, 0, 0] == 2
        return
    # Four pairs, each in the middle of a bond. The centre of inversion is the middle of one of them, the others are half a lattice vector away. So all are even at
    # k = 0, and at k = b / 2 those are odd whose place along b is one half.
    ways = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    assert odd == {k: 2 * int((np.rint(2 * np.array(k)) @ ways.T % 2).sum()) for k in odd}
    assert not run.metal and t['gap'] == pytest.approx(
        run.results['edges']['cbm'] - run.results['edges']['vbm']
    )
    assert t['gap'] > 0.2


def test_the_nearest_class_when_a_symmetry_moves_the_centre_of_inversion():
    """In diamond the pairs of states at the four corners L are even at three of them and odd at the fourth, or the other way round. An exchange of a filled and an
    empty pair there changes Z4 by 1 + 1 + 1 - 1 = 2, and not by 4, which would be no change."""
    si = bulk('Si')
    points = []
    for k in topology.opposite(None):
        halves = int(round(2 * k.sum()))
        corner = halves in (1, 3)
        turn = -1 if halves == 3 else 1
        odd = {0: 0, 1: 2, 2: 4, 3: 6}[halves]
        points.append(
            {
                'k': k.tolist(),
                'kind': halves,
                'odd': odd,
                'sign': -1 if odd // 2 % 2 else 1,
                'pure': 1.0,
                'gap': 2.0,
                'flip': 2.0 if corner else None,
                'levels': [[-3.0, turn], [0.0, -turn], [2.0, turn]],
                'sweep': [],
            }
        )
    raw = {'layer': None, 'nu': [0, 0, 0, 0], 'z4': 0, 'points': points, 'strength': [1], 'nu_strength': [0]}
    x = manybody.topology({**raw, 'direct_gap': 2.0}, S.to_dict(si))
    assert x['kind'] == 'none' and x['names'].count('L') == 4 and x['names'].count('X') == 3
    assert x['margin']['name'] == 'L' and x['margin']['eV'] == 2.0
    assert x['margin']['to'] == manybody.NAMES['order'][0]


def test_what_has_no_class(coupled, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    cell = np.eye(3) * 5
    with pytest.raises(ValueError, match='needs spin-orbit'):
        Calculation(cell, [('Si', 0, 0, 0)], {'Si': coupled}, 'PBE', 150, (1, 1, 1)).topology()
    with pytest.raises(ValueError, match='odd number'):
        Calculation(
            cell, [('Si', 0, 0, 0)], {'Si': coupled}, 'PBE', 150, (1, 1, 1), spin_orbit=True, charge=1
        ).topology()
