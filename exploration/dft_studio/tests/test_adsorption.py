"""Guests on surfaces: the places, how a guest is put there, the inputs of both programs, and what is concluded from the energies."""

import copy
import json

import numpy as np
import pytest
from ase import Atoms
from ase.build import graphene, mx2
from ase.calculators.emt import EMT
from ase.constraints import FixAtoms
from ase.data import covalent_radii

from studio import adsorption as A
from studio import builders, estimates, library, stability, workflow
from studio import structures as S
from studio.engines.downhill import Downhill


def crystal(name):
    return S.primitive(S.from_dict(library.get(name)))


def layer(at):
    at.pbc = True
    return at


# ---------------------------------------------------------------- places
def test_places_of_close_packed_copper():
    """The four classic places, at the heights and with the names of the literature: fcc continues the stacking, hcp lies above the second layer."""
    slab = builders.surface(crystal('cur-Cu-fcc'), (1, 1, 1), 8, 12)[0]
    found = {x['name']: x for x in A.places(slab)}
    assert list(found) == ['On top of Cu', 'Bridge Cu–Cu', 'Hollow (fcc)', 'Hollow (hcp)']
    z = np.sort(np.unique(slab.positions[:, 2].round(3)))[::-1]
    for name, depth in (('Hollow (hcp)', 1), ('Hollow (fcc)', 2)):
        below = [i for i in range(len(slab)) if abs(slab.positions[i, 2] - z[depth]) < 0.01]
        d = [
            A.between(slab.get_scaled_positions()[i, :2], found[name]['xy'], slab.cell[:2, :2]) for i in below
        ]
        assert min(d) < 0.02
    a = slab.cell.lengths()[0]
    top = found['On top of Cu']['xy']
    assert A.between(top, found['Bridge Cu–Cu']['xy'], slab.cell[:2, :2]) == pytest.approx(a / 2, abs=1e-3)
    assert A.between(top, found['Hollow (fcc)']['xy'], slab.cell[:2, :2]) == pytest.approx(
        a / 3**0.5, abs=1e-3
    )


@pytest.mark.parametrize(
    ('name', 'hkl', 'kinds'),
    [
        ('cur-Cu-fcc', (1, 0, 0), {'top': 1, 'bridge': 1, 'hollow': 1}),
        ('cur-Cu-fcc', (1, 1, 0), {'top': 1, 'bridge': 2, 'hollow': 1}),
        ('cur-Fe-bcc', (1, 1, 0), {'top': 1, 'bridge': 2, 'hollow': 1}),
        ('cur-MgO-rocksalt', (1, 0, 0), {'top': 2, 'bridge': 1, 'hollow': 1}),
        ('cur-TiO2-rutile', (1, 1, 0), {'top': 4, 'hollow': 1}),
    ],
)
def test_every_kind_of_place_once(name, hkl, kinds):
    L = A.places(builders.surface(crystal(name), hkl, 8, 12)[0])
    assert {k: sum(x['kind'] == k for x in L) for k in kinds} == kinds
    assert len({x['name'] for x in L}) == len(L)


def test_open_atoms_of_rutile_are_told_apart():
    """On (110) one titanium atom has lost a neighbour and takes guests, the other lies under the outer oxygen atoms."""
    L = A.places(builders.surface(crystal('cur-TiO2-rutile'), (1, 1, 0), 8, 12)[0])
    assert sorted(x['what'][:27] for x in L if 'above Ti with' in x['what']) == [
        'above Ti with 5 neighbours,',
        'above Ti with 6 neighbours,',
    ]


def test_places_do_not_depend_on_the_cell():
    """The same layer in a cell twice as large: the symmetry between its halves leaves the same places."""
    for at in (layer(graphene(vacuum=8)), layer(mx2('MoS2', a=3.18, vacuum=8))):
        one = [x['name'] for x in A.places(at)]
        assert one == [x['name'] for x in A.places(at.repeat((2, 2, 1)))]
        for n in ((2, 1, 1), (3, 2, 1)):  # cells without the symmetry of the layer are made small first
            _, extra, _ = A.landing(at.repeat(n), {'guest': 'atom:H'})
            assert one == [x['name'] for x in extra['adsorb']['all']] and extra['adsorb']['repeat'][0] >= 2
    assert [x['name'] for x in A.places(layer(graphene(vacuum=8)))] == ['On top of C', 'Bridge C–C', 'Hollow']


@pytest.mark.parametrize(
    ('name', 'hkl'),
    [
        ('cur-TiO2-rutile', [1, 1, 0]),
        ('cur-TiO2-anatase', [1, 0, 1]),
        ('cur-MgO-rocksalt', [1, 0, 0]),
        ('cur-GaAs-zincblende', [1, 1, 0]),
        ('cur-Si-diamond', [1, 1, 1]),
        ('cur-Fe-bcc', [1, 1, 0]),
        ('cur-Bi2Se3-tetradymite', [0, 0, 1]),
        ('cur-SrTiO3-perovskite', [1, 0, 0]),
        ('cur-CaF2-fluorite', [1, 1, 1]),
        ('cur-ZnO-wurtzite', [1, 0, 0]),
        ('cur-Li2O-fluorite', [1, 1, 1]),
        ('cur-BaZrO3-perovskite', [1, 0, 0]),
        ('cur-URu2Si2-thcr2si2', [0, 0, 1]),
        ('cur-BaFe2As2-thcr2si2', [0, 0, 1]),
        ('cur-CuFeS2-chalcopyrite', [1, 1, 2]),
    ],
)
def test_the_first_face_is_the_natural_one(name, hkl):
    """The faces along which these crystals cleave or whose energy is the lowest."""
    assert builders.first_face(crystal(name)) == hkl


# ---------------------------------------------------------------- guests
@pytest.mark.parametrize(
    ('name', 'unpaired', 'first'),
    [
        ('mol-g2-co', 0, 'C down'),
        ('mol-g2-h2o', 0, 'O down'),
        ('mol-g2-nh3', 0, 'N down'),
        ('mol-g2-co2', 0, 'flat'),
        ('mol-g2-c6h6', 0, 'flat'),
        ('mol-g2-ch4', 0, 'H down'),
        ('mol-g2-no', 1, 'N down'),
        ('mol-g2-o2', 2, 'flat'),
    ],
)
def test_how_molecules_land(name, unpaired, first):
    at, n = A.guest(name)
    assert n == unpaired and A.poses(at)[0][0] == first
    d = at.get_all_distances()
    for pose, _ in A.poses(at):
        r = A.turned(at, pose, 30)
        assert np.allclose(r.get_all_distances(), d) and np.linalg.norm(r.positions.mean(axis=0)) < 1e-6
        # turned, not mirrored
        assert np.linalg.det(np.linalg.lstsq(at.positions, r.positions, rcond=None)[0]) > -0.5
        if pose == 'flat':
            assert np.ptp(r.positions[:, 2]) < 0.1
        elif pose != 'up':
            assert r.symbols[int(r.positions[:, 2].argmin())] == pose.split()[0]


@pytest.mark.parametrize('n', [(1, 1, 1), (2, 1, 1), (2, 2, 1), (3, 2, 1)])
@pytest.mark.parametrize('turned', [False, True])
def test_a_layer_is_never_turned_over(n, turned):
    """A layer with sulfur on one side and selenium on the other: the guest lands on the side that is up."""
    at = layer(mx2('MoS2', a=3.2, vacuum=8))
    at.symbols[int(at.positions[:, 2].argmin() if turned else at.positions[:, 2].argmax())] = 'Se'
    small = A.smallest(at.repeat(n))
    assert len(small) == 3 and np.linalg.det(small.cell[:]) > 0 and abs(small.cell[0, 1]) < 1e-6
    between = lambda x: np.sort(x.get_all_distances(mic=True), axis=None)  # noqa: E731
    assert np.allclose(between(small), between(at), atol=1e-4)
    _, extra, _ = A.landing(at.repeat(n), {'guest': 'atom:H'})
    assert extra['adsorb']['all'][0]['name'] == ('On top of S' if turned else 'On top of Se')


def test_what_is_held():
    """The lower half of a cut face, however thin; nothing of a layer, however thick. For a structure that came flat the user decides."""
    hydrogen = {'guest': 'atom:H'}

    def held(at, **q):
        x = A.landing(at, {**hydrogen, **q})[1]['adsorb']
        return len(x['held']) / x['bare']

    copper, bismuth = crystal('cur-Cu-fcc'), crystal('cur-Bi2Se3-tetradymite')
    assert held(copper, hkl=[1, 1, 1], thickness=5) == pytest.approx(1 / 3)
    assert held(bismuth, layer=True) == 0
    slab = builders.surface(copper, (1, 1, 1), 5, 14)[0]
    slab.info.clear()
    assert (held(slab), held(slab, hold=True)) == (0, pytest.approx(1 / 3))
    slab = builders.surface(copper, (1, 1, 1), 9, 14)[0]
    assert (held(slab), held(slab, hold=False)) == (0.5, 0)


def test_every_guest_of_the_menu():
    for name, _ in A.FIRST:
        at, _ = A.guest(name)
        assert len(at) == 1 or A.poses(at)
    for bad in ('atom:Xx', 'atom:'):
        with pytest.raises(ValueError, match='not an element'):
            A.guest(bad)


def test_a_guest_starts_at_the_length_of_a_bond():
    at, extra, _ = A.build(layer(graphene(vacuum=8)), 'atom:H')
    x = extra['adsorb']
    assert x['repeat'] == [3, 3] and x['held'] == [] and at.get_initial_magnetic_moments()[-1] == 1
    clean = at[: x['bare']]
    # above the hollow the ring is so wide that the atom goes down to the least height instead
    bonded = [p for p in x['places'] if p['kind'] != 'hollow']
    assert len(bonded) == 2
    for p in bonded:
        near = (clean + Atoms('H', positions=p['positions'])).get_all_distances(mic=True)[-1, :-1].min()
        assert near == pytest.approx(1.05 * (covalent_radii[1] + covalent_radii[6]), abs=1e-3)


@pytest.mark.parametrize(
    'name',
    [
        'cur-TiO2-anatase',
        'cur-Si-diamond',
        'cur-Bi2Se3-tetradymite',
        'cur-C-graphite',
        'cur-ZnO-wurtzite',
        'cur-Cu-fcc',
    ],
)
@pytest.mark.parametrize('guest', ['atom:H', 'mol-g2-h2o'])
def test_a_guest_starts_outside_the_crystal(name, guest):
    """Also above a hollow so wide that it could fall in, as between the layers of graphite."""
    at = crystal(name)
    s, extra, places = A.landing(at, {'guest': guest, 'hkl': builders.first_face(at), 'thickness': 7})
    n = extra['adsorb']['bare']
    clean, top = s[:n], s.positions[:n, 2].max()
    for p in places:
        r = np.array(p['positions'])
        # an atom that can be seen from above and lies deeper may have its guest a little below the outermost ones
        assert r[:, 2].min() > top + (-1.0 if p['kind'] == 'top' else A.LEAST - 1e-3), p['name']
        d = (clean + Atoms('H' * len(r), positions=r)).get_all_distances(mic=True)[n:, :n]
        assert d.min() > 0.9, p['name']


def test_a_whole_molecule_only_touches_a_layer():
    at, extra, _ = A.build(layer(graphene(vacuum=8)), 'mol-g2-h2o')
    n = extra['adsorb']['bare']
    assert extra['adsorb']['start'] == 'touch'
    assert 3.0 < at.get_all_distances(mic=True)[n:, :n].min() < 3.5


@pytest.mark.parametrize('apart', [2.4, 5, 8])
def test_copies_keep_their_distance(apart):
    at, extra, _ = A.build(layer(graphene(vacuum=8)), 'atom:H', apart=apart)
    cell = at.cell[:2]
    d = min(np.linalg.norm(i * cell[0] + j * cell[1]) for i in range(-2, 3) for j in range(-2, 3) if i or j)
    assert d >= apart - 0.05
    n = extra['adsorb']['repeat'][0]
    assert n == 1 or (n - 1) * 2.46 < apart


def test_the_lower_half_stands_for_the_crystal():
    s, extra, _ = A.landing(crystal('cur-Cu-fcc'), {'guest': 'mol-g2-co', 'hkl': [1, 1, 1], 'thickness': 7})
    x = extra['adsorb']
    z = s.positions[: x['bare'], 2]
    assert 0 < len(x['held']) <= x['bare'] / 2
    assert z[x['held']].max() < np.delete(z, x['held']).min()
    # empty space on both sides, more above, where the guest needs it
    assert z.min() == pytest.approx(A.BELOW) and s.cell[2, 2] - s.positions[:, 2].max() >= A.ABOVE - 1e-6


def test_a_changed_structure_is_refused():
    s, extra, _ = A.build(layer(graphene(vacuum=8)), 'atom:H')
    q = {
        'goal': 'adsorb',
        'structure': S.to_dict(s[:-1]),
        'params': {'engine': 'gpaw', 'functional': 'PBE', 'kpts': [1, 1, 1]},
    }
    for extra_, text in ((extra, 'changed after'), ({}, 'first')):
        with pytest.raises(ValueError, match=text):
            workflow.build(dict(q, name='x', engine='gpaw', extra=extra_))


# ---------------------------------------------------------------- a whole run, with a model potential in place of DFT
def rest(at, held):
    at = at.copy()
    at.pbc = True
    at.set_constraint(FixAtoms(held))
    at.calc = EMT()
    if len(at) > 1:
        assert Downhill(at, logfile=None).run(fmax=0.01, steps=200)
    return at


@pytest.fixture(scope='module')
def oxygen():
    """Oxygen on copper (111), as the programs would leave it."""
    from studio import advisor

    s, extra, _ = A.landing(crystal('cur-Cu-fcc'), {'guest': 'atom:O', 'hkl': [1, 1, 1], 'thickness': 7})
    job, _ = workflow.prepare(
        {
            'goal': 'adsorb',
            'structure': S.to_dict(s),
            'extra': extra,
            'params': advisor.advise(s, 'adsorb', 'quick')['params'],
        }
    )
    x, q = job['extra']['adsorb'], A.parts(job)
    clean = rest(S.from_dict(q['clean']), x['held'])
    r = {'relaxed': True, 'places': []}
    for name in ('free', 'pair'):
        r[name] = {'energy': rest(S.from_dict(q[name]['structure']), []).get_potential_energy()}
    r['clean'] = {
        'energy': clean.get_potential_energy(),
        'symbols': clean.get_chemical_symbols(),
        'positions': clean.positions.tolist(),
        'takes': 4.8,
        'gap': {'metal': True},
    }
    for p in x['places']:
        at = clean.copy()
        at.set_constraint()
        at += Atoms('O', positions=p['positions'])
        at = rest(at, x['held'])
        r['places'].append(
            {
                'energy': at.get_potential_energy(),
                'symbols': at.get_chemical_symbols(),
                'positions': at.positions.tolist(),
                'takes': 5.3,
                'fmax': 0.01,
            }
        )
    return job, {'adsorb': r}


def test_oxygen_on_copper(oxygen):
    job, r = oxygen
    x = A.summary(job, r)
    q = r['adsorb']
    by = {p['name']: p for p in x['places']}
    e = {
        p['name']: y['energy'] - q['clean']['energy'] - q['free']['energy']
        for p, y in zip(x['places'], q['places'])
    }
    assert all(by[n]['energy'] == pytest.approx(e[n]) for n in e)
    assert by['Hollow (fcc)']['against_pair'] == pytest.approx(
        by['Hollow (fcc)']['energy'] + q['free']['energy'] - q['pair']['energy'] / 2
    )
    best = x['places'][x['best']]
    assert best['energy'] == min(e.values()) < by['On top of Cu']['energy'] - 0.1 and best['ends'].startswith(
        'Hollow'
    )
    assert best['bond'][:2] == ['O', 'Cu'] and 1.7 < best['bond'][2] < 2.2
    extra, said = {}, []
    out = A.sections(job, r, extra)
    assert out[0]['id'] == 'adsorb' and len(out[0]['table']['rows']) == 4
    assert all(len(row) == len(out[0]['table']['cols']) for row in out[0]['table']['rows'])
    A.trust(extra, lambda level, title, text, *more: said.append(title))
    assert 'Atoms as placed' not in said
    T = {}
    A.tables(lambda *v: ','.join(str(x) for x in v), T, extra)
    lines = T['adsorption'].splitlines()
    assert len(lines) == 5 and {len(line.split(',')) for line in lines} == {12}
    assert A.headline(x).startswith('hollow (')
    json.dumps(extra)


def test_the_sign_of_a_moment(oxygen):
    """It says something only next to a surface that has moments itself."""
    job, r = copy.deepcopy(oxygen)
    r['adsorb']['places'][0]['moment'] = -1.0
    assert A.summary(job, r)['places'][0]['moment'] == 1.0
    job['extra']['adsorb']['magnetic'] = True
    assert A.summary(job, r)['places'][0]['moment'] == -1.0


def test_a_guest_that_slides_is_followed(oxygen):
    """Also when the program folded it into the next cell."""
    job, r = oxygen
    x, r = job['extra']['adsorb'], json.loads(json.dumps(r))
    hollow = next(i for i, p in enumerate(x['places']) if p['name'] == 'Hollow (fcc)')
    top = next(i for i, p in enumerate(x['places']) if p['name'] == 'On top of Cu')
    moved = [dict(y) for y in r['adsorb']['places']]
    moved[top] = json.loads(json.dumps(moved[hollow]))
    cell = np.array(job['structure']['cell'])
    moved[top]['positions'][-1] = (np.array(moved[top]['positions'][-1]) + cell[0]).tolist()
    r['adsorb']['places'] = moved
    y = A.summary(job, r)['places'][top]
    assert y['ends'] == 'Hollow (fcc)' and 1 < y['slid'] < 2
    film = A.way(
        moved[top]['symbols'],
        cell,
        np.vstack([r['adsorb']['clean']['positions'], x['places'][top]['positions']]),
        np.array(moved[top]['positions']),
        x['bare'],
    )
    assert len(film['movers']) == 1 and np.linalg.norm(
        np.array(film['off'][0])[film['movers'][0], :2]
    ) == pytest.approx(y['slid'], abs=1e-3)


def test_places_without_a_result_are_named(oxygen):
    job, r = oxygen
    r = json.loads(json.dumps(r))
    r['adsorb']['places'] = [
        {'failed': 'The self-consistency loop did not converge.'},
        *r['adsorb']['places'][1:3],
    ]
    x = A.summary(job, r)
    assert 'failed' in x['places'][0] and x['places'][x['best']]['energy'] < 0 and len(x['places']) == 3
    said = []
    A.trust({'adsorb': x}, lambda level, title, text, *more: said.append(text))
    assert any('On top of Cu' in t for t in said)
    assert A.summary(job, {'adsorb': {'places': []}}) is None


# ---------------------------------------------------------------- time and temperature
@pytest.mark.parametrize('energy', [0.3, 0.8, 1.5, 3.0])
def test_when_a_guest_leaves(energy):
    """Redhead's formula against the solution of the rate equation for a surface that warms by 1 K a second."""
    T = np.linspace(1, 2000, 400000)
    rate = A.TRIES * np.exp(-energy / (A.BOLTZMANN * T))
    gone = np.concatenate([[0], np.cumsum((rate[1:] + rate[:-1]) / 2 * np.diff(T))])
    peak = T[np.argmax(rate * np.exp(-gone))]
    assert A.leaves(energy) == pytest.approx(peak, rel=0.02)


def test_atoms_of_a_gas_leave_in_pairs(oxygen):
    """Two atoms that leave as one molecule pay twice what each holds against half of it; an atom without a gas leaves alone."""
    assert A.exit_(2.7, 0.45) == (0.9, True)  # as hydrogen on platinum
    assert A.leaves(0.9) == pytest.approx(330, abs=25) and A.leaves(2.7) > 900
    assert A.exit_(1.0, 0.8) == (1.0, False)  # an atom of a molecule that hardly holds together
    assert A.exit_(1.0, None) == (1.0, False)
    job, r = oxygen
    for shift, leaves in ((0.0, None), (8.0, 'when two meet')):  # a gas in which the atoms hold more firmly
        q = {**r['adsorb'], 'pair': {'energy': r['adsorb']['pair']['energy'] - shift}}
        x = A.summary(job, {'adsorb': q})
        best = x['places'][x['best']]
        assert x['holds'] == pytest.approx(min(-best['energy'], -2 * best['against_pair']))
        life = {i['label']: i['value'] for i in A.sections(job, {'adsorb': q}, {})[1]['items']}
        if leaves:
            assert life['Leaves'] == leaves and x['leaves'] is None and x['stays'] is None
        else:
            assert life['Leaves at about'] == pytest.approx(A.leaves(x['holds']))


def test_how_long_a_guest_stays():
    assert A.stays(0.0) == pytest.approx(1e-13) and A.leaves(-0.1) is None
    assert [A.duration(t) for t in (2e-12, 3e-3, 90, 7200, 1e6, 1e15)] == [
        '2 ps',
        '3 ms',
        '1.5 minutes',
        '2 hours',
        '12 days',
        'longer than anyone can wait',
    ]


# ---------------------------------------------------------------- inputs
def job_for(engine, guest='atom:H', **more):
    from studio import advisor

    s, extra, _ = A.landing(crystal('cur-Cu-fcc'), {'guest': guest, 'hkl': [1, 1, 1], 'thickness': 7})
    p = advisor.advise(s, 'adsorb', 'quick')['params']
    p.update(engine=engine, **more)
    if engine == 'qe':
        p['ecut'] = 800
    return workflow.prepare({'goal': 'adsorb', 'structure': S.to_dict(s), 'extra': extra, 'params': p})


def test_espresso_holds_the_lower_half():
    job, b = job_for('qe')
    x = job['extra']['adsorb']
    lines = b['files']['place_1.in'].split('ATOMIC_POSITIONS crystal\n')[1].splitlines()[: x['bare'] + 1]
    assert [i for i, line in enumerate(lines) if line.endswith('  0 0 0')] == x['held']
    assert [s['name'] for s in b['steps'] if s['kind'] == 'pw'] == [
        'free',
        'pair',
        'clean',
        *[f'place_{i + 1}' for i in range(4)],
    ]
    # A free hydrogen atom has one unpaired electron, a hydrogen molecule none. With exactly one pw.x leaves out a part of the energy
    assert 'tot_magnetization = 0.99999\n' in b['files']['free.in'] and 'nspin' not in b['files']['pair.in']
    # moments start on the guest alone
    assert job['params']['spin'] and 'nspin' not in b['files']['clean.in']
    text = b['files']['place_1.in']
    assert 'starting_magnetization(1) = 0.0\n' in text and 'starting_magnetization(2) = 0.9' in text
    assert all(line.isascii() for line in text.splitlines())


def test_gpaw_script(tmp_path):
    job, b = job_for('gpaw')
    text = b['files']['calc.py']
    compile(text, 'calc.py', 'exec')
    assert (
        f'HELD = {job["extra"]["adsorb"]["held"]}' in text and 'from ase.constraints import FixAtoms' in text
    )
    assert "ALONE = [('free', free, 1), ('pair', pair, 0)]" in text and text.isascii()


def test_free_guests_have_their_own_box():
    job, _ = job_for('gpaw', 'atom:O')
    q = A.parts(job)
    assert (q['free']['unpaired'], q['pair']['unpaired']) == (2, 2)
    assert min(np.linalg.norm(q['free']['structure']['cell'], axis=1)) >= 2 * stability.BOX
    job, _ = job_for('gpaw', 'mol-g2-co')
    assert A.parts(job)['pair'] is None


def test_the_time_grows_with_the_number_of_places():
    s, extra, _ = A.landing(crystal('cur-Cu-fcc'), {'guest': 'atom:H', 'hkl': [1, 1, 1], 'thickness': 7})
    job, _ = job_for('gpaw')
    one = json.loads(json.dumps(job))
    one['extra']['adsorb']['places'] = one['extra']['adsorb']['places'][:1]
    assert 1.5 < estimates.estimate(job, 1)['seconds'] / estimates.estimate(one, 1)['seconds'] < 4
    assert [o['name'] for o in workflow.orders(job)][:3] == ['H alone', 'H2', 'Clean surface']
