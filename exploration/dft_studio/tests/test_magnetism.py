"""Magnetic arrangements, exchange constants, ordering temperatures and spin waves against cases with known answers."""

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.spacegroup import crystal

from studio import advisor, library, magnetic_order
from studio import magnetism as M
from studio import structures as S
from studio.engines import gpaw, vasp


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
    T = M.Heisenberg(at, [2.0], [{'pair': ['Mn', 'Mn'], 'd': d, 'value': 0.01}]).temperatures()
    t = {k: v * M.KB / 0.01 for k, v in T.items()}
    assert t['mean_field'] == pytest.approx(n / 3, rel=1e-3)
    assert 0.88 * exact < t['spherical'] < exact < t['mean_field']


def test_spherical_value_of_the_simple_cubic_lattice():
    """Watson's integral: k T / J = 6 / (3 x 1.516386)."""
    at = lattice('sc')
    T = M.Heisenberg(at, [2.0], [{'pair': ['Mn', 'Mn'], 'd': 4.0, 'value': 0.01}]).temperatures(20)
    assert T['spherical'] * M.KB / 0.01 == pytest.approx(6 / (3 * 1.516386), rel=0.01)


def test_a_single_layer_does_not_order():
    at = lattice('sc')
    at.set_cell([4, 4, 20.0])
    T = M.Heisenberg(at, [2.0], [{'pair': ['Mn', 'Mn'], 'd': 4.0, 'value': 0.01}]).temperatures()
    assert T['spherical'] == 0 and T['mean_field'] > 0


def test_spin_waves_of_a_ferromagnet():
    """E(q) = (2 / m) sum_j J (1 - cos q.R), with m in Bohr magnetons."""
    at = lattice('sc')
    H = M.Heisenberg(at, [5.0], [{'pair': ['Mn', 'Mn'], 'd': 4.0, 'value': 0.01}])
    q = np.array([[0.3, 0, 0], [0.2, 0.5, 0.1]])
    E, grow = H.magnons(q)
    want = 2 / 5 * 0.01 * 2 * (1 - np.cos(q * 4)).sum(1)
    assert E[:, 0] == pytest.approx(want) and grow < 1e-12


def test_spin_waves_of_a_layer_run_within_its_plane():
    """A square lattice with four neighbours, along the points of the square, not of the box around it: M lies 8 neighbour steps up, X 4."""
    layer = Atoms('Mn', cell=[4, 4, 20.0], pbc=True)
    H = M.Heisenberg(layer, [5.0], [{'pair': ['Mn', 'Mn'], 'd': 4.0, 'value': 0.01}])
    w = magnetic_order._spin_waves(H, layer)
    assert [n for _, n in w['ticks']] == ['M', 'G', 'X', 'M']
    E = dict(zip(np.round(w['x'], 4), np.array(w['E'])[:, 0]))
    at = {n: E[min(E, key=lambda x, v=v: abs(x - v))] for v, n in w['ticks']}
    assert at['G'] == pytest.approx(0, abs=1e-6)
    assert at['X'] == pytest.approx(1e3 * 2 / 5 * 0.01 * 4, rel=1e-6)
    assert at['M'] == pytest.approx(2 * at['X'], rel=1e-6) and w['top'] == pytest.approx(at['M'], rel=1e-6)


def test_spin_waves_of_an_antiferromagnet():
    """E(q) = (2 / m) sqrt(J(0)^2 - J(q)^2), linear at small q, and with an easy axis (2 / m) sqrt((|J(0)| + 2K)^2 - J(q)^2)."""
    o = next(o for o in M.orders(lattice('sc')) if signature(o)[0] == (6, -6))
    J, K, m = -0.01, 0.0005, 4.0
    q = np.array([[0.05, 0, 0], [0.3, 0.2, 0.1]])
    jq = 2 * J * np.cos(q * 4).sum(1)
    for k in (0, K):
        H = M.Heisenberg(
            o['atoms'], [m * s for s in o['spins']], [{'pair': ['Mn', 'Mn'], 'd': 4.0, 'value': J}], (k, k)
        )
        E, grow = H.magnons(q)
        want = 2 / m * np.sqrt((6 * abs(J) + 2 * k) ** 2 - jq**2)
        assert E[:, 0] == pytest.approx(want) and E[:, 1] == pytest.approx(want) and grow < 1e-9
        assert H.soft() > -1e-9


def test_the_wrong_arrangement_is_noticed():
    at = lattice('sc')
    H = M.Heisenberg(at, [5.0], [{'pair': ['Mn', 'Mn'], 'd': 4.0, 'value': -0.01}])
    assert H.soft() < -0.01


def test_magnetic_layers_far_apart_are_seen():
    """MnBi2Te4: the layers of Mn are 13.6 Angstrom apart, and it orders ferromagnetic in them, antiferromagnetic between them."""
    at = S.from_dict(library.get('cur-MnBi2Te4-mnbi2te4'))
    O = M.orders(at)
    assert any(o['planes'] == ('[0 0 1]', '↑↓') and signature(o) == [(6, 6), (6, 6)] for o in O)


def test_only_the_large_moments_are_arranged():
    at = bulk('Mn', 'fcc', a=5.9) + bulk('Ni', 'fcc', a=5.9)
    assert M.elements(at) == ['Mn'] and M.elements(bulk('Ni')) == ['Ni'] and M.elements(bulk('Si')) == []


def test_dipoles_wherever_the_atoms_and_the_cell_are():
    """The sum over the lattice: the same for another choice of the cell, and for atoms written a few cells away; a layer has no neighbours above."""
    at = S.from_dict(library.get('cur-MnF2-rutile'))
    moments = [5.0, -5.0, 0, 0, 0, 0]
    T = M.dipole_tensor(at, moments)
    far = at.copy()
    far.positions += at.cell[0] * 2 - at.cell[2]
    far.positions[1] += at.cell[1] * 3
    skewed = at.copy()
    skewed.set_cell(at.cell[:] + np.outer([0, 1, 0], at.cell[0]))
    assert np.allclose(M.dipole_tensor(far, moments), T, rtol=0, atol=1e-10)
    assert np.allclose(M.dipole_tensor(skewed, moments), T, rtol=0, atol=1e-10)
    assert T[2, 2] < T[0, 0] == pytest.approx(T[1, 1], abs=1e-12)  # the dipoles of MnF2 make c the easy axis
    # a square layer of moments, distance a, in units of m^2/a^3: sum over the plane of 1/r^3 = 9.0336; across the plane +, in it -1/2 of that
    a = 4.0
    layer = Atoms('Mn', cell=[a, a, 60], pbc=[True, True, False])
    T = M.dipole_tensor(layer, [1], reach=1600.0) * a**3 / (M.DIPOLE / 2)
    assert np.diag(T) == pytest.approx([-9.0336 / 2, -9.0336 / 2, 9.0336], rel=0.01)


def test_dipoles_of_the_simple_cubic_lattice():
    """Luttinger and Tisza (1946): the best order is chains along the moments that alternate like a chessboard, -2.676 m^2/a^3 for each."""
    a = 3.0
    at = bulk('Mn', 'sc', a=a).repeat((2, 2, 1))
    s = [(-1) ** round((x + y) / a) for x, y, _ in at.positions]
    T = M.dipole_tensor(at, s)
    along, across = T[2, 2], T[0, 0]
    assert along / 4 / M.DIPOLE * a**3 == pytest.approx(-2.676, abs=0.003)
    assert across == pytest.approx(-along / 2, rel=1e-3)
    assert np.abs(M.dipole_tensor(bulk('Mn', 'fcc', a=a), [1])).max() < 1e-4 * M.DIPOLE


def test_a_quantum_spin_orders_at_a_higher_temperature():
    at = bulk('Mn', 'sc', a=3.0)
    H = M.Heisenberg(at, [5.0], [{'pair': ['Mn', 'Mn'], 'd': 3.0, 'n': 6, 'value': 0.01}])
    a, b = H.temperatures(), H.temperatures(quantum=True)
    assert b['spherical'] / a['spherical'] == pytest.approx(1.4) and b['mean_field'] / a[
        'mean_field'
    ] == pytest.approx(1.4)


def test_a_plane_leaves_one_spin_wave_without_a_gap():
    """Two sublattices, z neighbours each: w^2 = 2 Kx (2 Ky + 2 z J) / S^2 and the same with x and y exchanged."""
    at = next(o for o in M.orders(bulk('Mn', 'sc', a=3.0)) if o['cells'] == 2)
    J, S, K = 0.004, 2.5, 0.0003
    H = M.Heisenberg(
        at['atoms'],
        [5 * s for s in at['spins']],
        [{'pair': ['Mn', 'Mn'], 'd': 3.0, 'n': 6, 'value': -J}],
        (0.0, K),
    )
    w, grow = H.magnons([[0, 0, 0]])
    assert w[0] == pytest.approx([0, np.sqrt(2 * K * 2 * 6 * J) / S], abs=1e-6) and grow < 1e-6


def test_the_cost_of_an_axis_is_recovered_from_a_few_directions():
    at = bulk('MnO', 'rocksalt', a=4.445)
    o = next(o for o in M.orders(at) if o['planes'] == ('[1 1 1]', '↑↓'))
    n = np.ones(3) / np.sqrt(3)
    true = 0.3 * (np.outer(n, n) - np.eye(3) / 3)
    ways = [v for _, v in M.directions(o['atoms'], o['spins'])]
    T = M.tensor(o['atoms'], o['spins'], ways, [7 + v @ true @ v for v in ways])
    assert np.allclose(T, true, atol=1e-8)
    cost, v = np.linalg.eigh(M.dipole_tensor(o['atoms'], [5 * s for s in o['spins']]))
    assert (
        M.name_axis(v[:, 2], 4.445 * np.eye(3)) == '[1 1 1]'
    )  # MnO: the dipoles keep the moments in the plane across [1 1 1]
    assert cost[1] - cost[0] < 1e-3 * (cost[2] - cost[0])


def antiferromagnet():
    """MnO with alternating (111) layers, and the arrangement as orders() gives it."""
    at = bulk('MnO', 'rocksalt', a=4.445)
    kind = M.orders(at)[1]
    both = kind['atoms'].copy()
    both.set_initial_magnetic_moments(4.0 * np.array(kind['spins']))
    return at, both


def test_a_structure_carries_its_order():
    """The order that was found goes into later runs: through the page, into the input files, and into the picture."""
    at, both = antiferromagnet()
    s = S.to_dict(both)
    assert np.allclose(S.from_dict(s).get_initial_magnetic_moments(), s['moments'])
    assert len(S.primitive(both)) == len(both) == 4  # the smaller cell cannot hold the order
    assert min(S.view(both)['spins']) == -4 and 'moments' not in S.to_dict(at)
    p = {**advisor.advise(both, 'bands')['params'], 'options': {}}
    assert p['spin'] and not [x for x in advisor.validate(both, p, 'bands') if x['level'] == 'error']
    assert any(
        'Quantum ESPRESSO' in x['text'] for x in advisor.validate(both, {**p, 'engine': 'qe'}, 'bands')
    )
    job = {'name': 'MnO', 'goal': 'scf', 'structure': s, 'params': p, 'extra': {}}
    want = [f'{m:g}' for m in s['moments']]
    assert f'set_initial_magnetic_moments([{", ".join(want)}])' in gpaw.script(job)[0]
    incar = vasp.build(job)['files']['INCAR']
    assert sorted(incar.split('MAGMOM')[1].split('=')[1].split('\n')[0].split()) == sorted(want)


def test_results_of_a_model_magnet():
    """Energies made from known couplings, with a different error in every cell as a small cutoff gives: the couplings come back."""
    at = bulk('MnO', 'rocksalt', a=4.445)
    keys, joint = M.shells(at)
    J, moment = np.array([-0.008, -0.006]), 4.5
    runs = []
    for i, k in enumerate(M.orders(at)):
        n = sum(1 for s in k['spins'] if s)
        for ferro in (True, False):
            spins = np.abs(k['spins']) if ferro else np.array(k['spins'])
            if not ferro and i == 0:
                continue
            pairs = M.alignment(k['atoms'], spins, keys)[: len(J)]
            runs.append(
                {
                    'name': 'Ferromagnetic' if ferro else k['name'],
                    'kpts': [4, 4, 4],
                    'start': (4.0 * spins).tolist(),
                    'cell': k['atoms'].cell[:].tolist(),
                    'atoms': S.to_dict(k['atoms'])['atoms'],
                    'energy': n * (-20.0 + 0.1 * i - float(pairs @ J) / 2),
                    'moments': (moment * spins).tolist(),
                    'total': moment * float(spins.sum()),
                    'gap': {'metal': False, 'gap': 2.0},
                }
            )
    x = magnetic_order.summary({'runs': runs})
    assert x['kind'] == 'antiferromagnet' and x['names'][x['lowest']].endswith('[1 1 1] \u2191\u2193')
    assert x['names'].count('Ferromagnetic') == 1 and x['between_cells_meV'] == pytest.approx(300, rel=0.01)
    assert [v['value'] for v in x['exchange']['J']] == pytest.approx(J.tolist())
    assert magnetic_order.found({'runs': runs}).get_initial_magnetic_moments().sum() == 0
    assert '118 K' in magnetic_order.describe(library.get('cur-MnO-rocksalt')['magnet'])


@pytest.mark.parametrize(
    'name, U',
    [
        ('MnTe', {'Mn'}),  # semiconductors: d electrons stay on their atom
        ('MnBi2Te4', {'Mn'}),
        ('NiO', {'Ni'}),
        ('NiS2', {'Ni'}),
        ('CoS2', set()),  # metals
        ('LaFeAsO', set()),
        ('MnAs', set()),
        ('Fe', set()),
        ('EuCd2As2', {'Eu'}),  # f electrons stay anyway
    ],
)
def test_a_hubbard_u_where_electrons_are_localised(name, U):
    r = next(x for x in library.everything() if x['formula'] == name and x['id'].startswith('cur-'))
    for goal in ('scf', 'magnetic'):
        p = advisor.advise(S.from_dict(r), goal, gap=r.get('gap_exp'))['params']
        assert set(p['U']) == U and (p['functional'] == 'PBE+U') == bool(U)


def test_the_symmetry_of_the_crystal_not_of_the_cell():
    """A ferromagnet in a doubled cell is still cubic: its three edges are equal, and nothing of second order is left."""
    at = bulk('MnO', 'rocksalt', a=4.445)
    twice = next(k for k in M.orders(at) if k['name'].endswith('[0 0 1] \u2191\u2193'))
    ferro = np.abs(twice['spins'])
    assert (
        len(M.rotations(twice['atoms'], ferro)) == 48 > len(M.rotations(twice['atoms'], ferro, crystal=False))
    )
    names, ways = zip(*M.directions(twice['atoms'], ferro))
    groups = M.equal_ways(twice['atoms'], ferro, np.array(ways))
    assert [names[i] for i in groups[0]] == ['[0 0 1]', '[1 0 0]'] and len(groups) == 3
    assert (
        np.abs(M.tensor(twice['atoms'], ferro, np.array(ways), np.arange(len(ways), dtype=float))).max()
        < 1e-9
    )
    # with the moments alternating along [0 0 1] this direction is special
    assert len(M.rotations(twice['atoms'], twice['spins'])) == 16


def test_an_arrangement_is_described_in_its_smallest_cell():
    """A ferromagnet found in a doubled cell has one spin wave per atom of the crystal, not two that are folded back."""
    at = bulk('MnO', 'rocksalt', a=4.445)
    twice = next(k for k in M.orders(at) if k['name'].endswith('[0 0 1] \u2191\u2193'))
    small, m = M.smallest(twice['atoms'], np.abs(twice['spins']) * 5)
    assert len(small) == 2 and sorted(m) == [0, 5] and small.get_volume() == pytest.approx(at.get_volume())
    J = [{'pair': ['Mn', 'Mn'], 'd': 4.445 / np.sqrt(2), 'value': 0.001}]
    q = [[0.2, 0.1, 0.4]]
    one = M.Heisenberg(small, m, J).magnons(q)[0]
    two = M.Heisenberg(twice['atoms'], np.abs(twice['spins']) * 5, J).magnons(q)[0]
    assert one.shape == (1, 1) and np.abs(two - one[0, 0]).min() < 1e-9
    same, m = M.smallest(twice['atoms'], twice['spins'])
    assert len(same) == 4 and sorted(m) == [-1, 0, 0, 1]


def test_a_cell_with_many_moments_is_refused_kindly():
    """Going through every pattern of 19 moments would take hours; before, nothing at all was found and the page failed."""
    at = S.from_dict(library.get('aflow-AB18C8_cF108_225_a_eh_f'))
    found = M.orders(at)
    assert [o['name'] for o in found] == ['Ferromagnetic']
    p = advisor.advise(at, 'magnetic')['params']
    assert any('19 atoms' in x['text'] for x in advisor.validate(at, p, 'magnetic') if x['level'] == 'error')


@pytest.mark.parametrize('name', ['cur-Fe2O3-corundum', 'aflow-A2B_oP12_62_2c_c', 'cur-CuFeS2-chalcopyrite'])
def test_every_neighbour_belongs_to_one_shell(name):
    """Shells may lie less than 0.05 A apart."""
    from ase.neighborlist import neighbor_list

    at = S.primitive(S.from_dict(library.get(name)))
    keys, _ = M.shells(at)
    assert any(b[2] - a[2] < 0.05 for a, b in zip(keys, keys[1:]) if a[:2] == b[:2])
    d = neighbor_list('d', at[M.carriers(at)], max(k[4] for k in keys) + 1e-3)
    N = M.counts(at, keys)
    assert N.sum() == len(d)
    # and the model gives back the energies that its couplings were made from
    m = [M.MOMENT[e] if i in M.carriers(at) else 0 for i, e in enumerate(at.get_chemical_symbols())]
    J = [
        {'pair': list(k[:2]), 'd': k[2], 'within': list(k[3:]), 'value': 0.001 * (i + 1)}
        for i, k in enumerate(keys[:4])
    ]
    H = M.Heisenberg(at, m, J)
    whole = sum(j['value'] * n for j, n in zip(J, N.sum((1, 2))))
    assert H.field(np.zeros(3)).real.sum() == pytest.approx(whole)


def test_moments_of_two_elements_do_not_cancel():
    """Iron up and nickel down in equal numbers: a ferrimagnet."""
    at = Atoms('FeNi', cell=[2.9] * 3, scaled_positions=[[0] * 3, [0.5] * 3], pbc=True)
    first = M.orders(at, most=2, atoms=2, kinds=['Fe', 'Ni'])
    assert [o['name'].split()[0] for o in first] == ['Ferromagnetic', 'Ferrimagnetic']
