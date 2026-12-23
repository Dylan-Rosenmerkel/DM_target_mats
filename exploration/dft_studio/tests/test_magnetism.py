"""Magnetic arrangements, exchange constants, ordering temperatures and spin waves against cases with known answers."""

import numpy as np
import pytest
from ase.build import bulk
from ase.spacegroup import crystal

from studio import magnetism as M


def lattice(kind, a=4.0):
    return bulk('Mn', kind, a=a)


def signature(o):
    keys = M.shells(o['atoms'])[0][:2]
    n = M.counts(o['atoms'], keys).sum((1, 2)) / len(M.carriers(o['atoms']))
    return [(round(a, 3), round(c, 3)) for a, c in zip(n, M.alignment(o['atoms'], o['spins'], keys))]


@pytest.mark.parametrize(
    'kind, first',
    [
        ('sc', [(6, -6), (12, 12)]),  # G type
        ('bcc', [(8, -8), (6, 6)]),
        ('fcc', [(12, -4), (6, 6)]),  # type I: an fcc lattice is frustrated, 8 of 12 at most
    ],
)
def test_the_textbook_antiferromagnets_are_found(kind, first):
    O = M.orders(lattice(kind), most=4)
    assert O[0]['name'] == 'Ferromagnetic' and len(O) == 4
    assert signature(O[1]) == first
    S = [tuple(signature(o)) for o in O]
    assert len(set(S)) == len(S)


def test_type_two_order_of_rock_salt():
    mno = crystal(
        ['Mn', 'O'],
        [(0, 0, 0), (0.5, 0.5, 0.5)],
        spacegroup=225,
        cellpar=[4.44] * 3 + [90] * 3,
        primitive_cell=True,
    )
    O = M.orders(mno)
    two = next(o for o in O if signature(o) == [(12, 0), (6, -6)])
    assert two['planes'] == ('[1 1 1]', '↑↓') and len(two['atoms']) == 4 and two['net'] == 0


def test_layers_alternate_in_the_order_of_type_a():
    at = bulk('Mn', 'sc', a=3.0)
    at.set_cell([3, 3, 5.0], scale_atoms=True)
    assert ('[0 0 1]', '↑↓') in [o['planes'] for o in M.orders(at)]


def test_exchange_constants_come_back_from_their_own_energies():
    J = [0.010, -0.004]
    O = M.orders(lattice('fcc'), most=4)
    runs = []
    for o in O:
        c = M.alignment(o['atoms'], o['spins'], M.shells(o['atoms'])[0][:2])
        n = sum(1 for s in o['spins'] if s)
        runs.append(
            {'atoms': o['atoms'], 'spins': o['spins'], 'energy': n * (-3.0 - (J[0] * c[0] + J[1] * c[1]) / 2)}
        )
    x = M.exchange(runs, most=2)
    assert [j['value'] for j in x['J']] == pytest.approx(J, abs=1e-9)
    assert x['base'] == pytest.approx(-3) and x['misfit'] < 1e-9
    assert [j['n'] for j in x['J']] == [12, 6]


@pytest.mark.parametrize('kind, n, exact', [('sc', 6, 1.4429), ('bcc', 8, 2.0540), ('fcc', 12, 3.1530)])
def test_ordering_temperature_brackets_the_exact_one(kind, n, exact):
    """Monte Carlo values for the classical Heisenberg ferromagnet with nearest neighbours: K. Chen et al., Phys. Rev. B 48, 3249 (1993);
    fcc: high-temperature series."""
    at = lattice(kind)
    d = M.shells(at)[0][0][2]
    T = M.Heisenberg(at, [{'pair': ['Mn', 'Mn'], 'd': d, 'value': 0.01}], [2.0]).temperatures()
    t = {k: v * M.KB / 0.01 for k, v in T.items()}
    assert t['mean_field'] == pytest.approx(n / 3, rel=1e-3)
    assert 0.88 * exact < t['spherical'] < exact < t['mean_field']


def test_spherical_value_of_the_simple_cubic_lattice():
    """Watson's integral: k T / J = 6 / (3 x 1.516386)."""
    at = lattice('sc')
    T = M.Heisenberg(at, [{'pair': ['Mn', 'Mn'], 'd': 4.0, 'value': 0.01}], [2.0]).temperatures(20)
    assert T['spherical'] * M.KB / 0.01 == pytest.approx(6 / (3 * 1.516386), rel=0.01)


def test_a_single_layer_does_not_order():
    at = lattice('sc')
    at.set_cell([4, 4, 20.0])
    T = M.Heisenberg(at, [{'pair': ['Mn', 'Mn'], 'd': 4.0, 'value': 0.01}], [2.0]).temperatures()
    assert T['spherical'] == 0 and T['mean_field'] > 0


def test_spin_waves_of_a_ferromagnet():
    """E(q) = (2 / m) sum_j J (1 - cos q.R), with m in Bohr magnetons."""
    at = lattice('sc')
    H = M.Heisenberg(at, [{'pair': ['Mn', 'Mn'], 'd': 4.0, 'value': 0.01}], [5.0])
    q = np.array([[0.3, 0, 0], [0.2, 0.5, 0.1]])
    E, grow = H.magnons(q)
    want = 2 / 5 * 0.01 * 2 * (1 - np.cos(q * 4)).sum(1)
    assert E[:, 0] == pytest.approx(want) and grow < 1e-12


def test_spin_waves_of_an_antiferromagnet():
    """E(q) = (2 / m) sqrt(J(0)^2 - J(q)^2), linear at small q, and with an easy axis (2 / m) sqrt((|J(0)| + 2K)^2 - J(q)^2)."""
    o = next(o for o in M.orders(lattice('sc')) if signature(o)[0] == (6, -6))
    J, K, m = -0.01, 0.0005, 4.0
    q = np.array([[0.05, 0, 0], [0.3, 0.2, 0.1]])
    jq = 2 * J * np.cos(q * 4).sum(1)
    for k in (0, K):
        H = M.Heisenberg(
            o['atoms'], [{'pair': ['Mn', 'Mn'], 'd': 4.0, 'value': J}], [m * s for s in o['spins']], k
        )
        E, grow = H.magnons(q)
        want = 2 / m * np.sqrt((6 * abs(J) + 2 * k) ** 2 - jq**2)
        assert E[:, 0] == pytest.approx(want) and E[:, 1] == pytest.approx(want) and grow < 1e-9
        assert H.soft() > -1e-9


def test_the_wrong_arrangement_is_noticed():
    at = lattice('sc')
    H = M.Heisenberg(at, [{'pair': ['Mn', 'Mn'], 'd': 4.0, 'value': -0.01}], [5.0])
    assert H.soft() < -0.01


def test_magnetic_layers_far_apart_are_seen():
    """MnBi2Te4: the layers of Mn are 13.6 Angstrom apart, and it orders ferromagnetic in them, antiferromagnetic between them."""
    from studio import library
    from studio import structures as S

    at = S.from_dict(library.get('cur-MnBi2Te4-mnbi2te4'))
    O = M.orders(at)
    assert any(o['planes'] == ('[0 0 1]', '↑↓') and signature(o) == [(6, 6), (6, 6)] for o in O)


def test_only_the_large_moments_are_arranged():
    at = bulk('Mn', 'fcc', a=5.9) + bulk('Ni', 'fcc', a=5.9)
    assert M.elements(at) == ['Mn'] and M.elements(bulk('Ni')) == ['Ni'] and M.elements(bulk('Si')) == []
