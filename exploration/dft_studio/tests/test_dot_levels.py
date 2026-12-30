"""Quantum dots: from the numbers of a run to the answer. The numbers are invented so that the answer is known."""

import ast
import itertools
import json

import numpy as np
import pytest
from ase import Atoms, units
from ase.build import bulk, graphene
from ase.data import covalent_radii
from scipy.spatial import cKDTree

from studio import advisor, config, dot_levels, dots, estimates, report, run_pages, server_tools
from studio import structures as S
from studio.engines import gpaw, gpaw_dots

SI = bulk('Si', a=5.431)
SHEET = graphene(vacuum=6)
SHEET.pbc = True


def request(at=SI, options=None, params=None, **kw):
    """A job for a dot of this crystal."""
    s, extra, k = dots.dot(at, **{'width': 7, **kw})
    p = advisor.advise(s, 'dots', 'standard')['params']
    p.update(kpts=k, options=options or {}, **(params or {}))
    return {
        'id': 'x',
        'name': 'dot',
        'goal': 'dots',
        'engine': 'gpaw',
        'cores': 1,
        'structure': S.to_dict(s),
        'params': p,
        'extra': extra,
    }


def edges(low, high):
    if high <= low:
        return {'metal': True}
    return {'metal': False, 'gap': high - low, 'vbm': low, 'cbm': high}


def levels(e, filled, zones=(0.6, 0.4, 0)):
    return {'first': 0, 'filled': filled, 'e': list(e), 'zones': [list(zones)] * len(e)}


def result(job, e=(-6.0, -5.0, -1.0, 0.0), filled=2, crystal=(-4.0, -3.0), lift=0.0, **dots_):
    """What a run would have written: levels e, the edges of the crystal, and how much higher the potential lies in the dot."""
    return {
        'gap': edges(e[filled - 1], e[filled]),
        'dots': {
            'crystal': {'gap': edges(*crystal), 'potential': {'Si': -2.0}},
            'potential': {'Si': -2.0 + lift},
            'levels': [levels(e, filled)],
            **dots_,
        },
    }


def test_the_size_opens_the_gap_on_both_sides():
    job = request()
    x = dot_levels.view(job, result(job, lift=0.5))
    assert (x['gap'], x['crystal']['gap'], x['opening']) == (4.0, 1.0, 3.0)
    # in the dot the bands of the crystal would end at -3.5 and begin at -2.5
    assert x['shift'] == pytest.approx({'filled': 1.5, 'empty': 1.5})
    assert sum(x['shift'].values()) == pytest.approx(x['opening'])
    assert dot_levels.headline(x) == 'gap 4.00 eV, +3.00 eV against the crystal'


def test_metals_have_nothing_to_open():
    job = request()
    x = dot_levels.view(job, result(job, crystal=(1.0, 0.0)))
    assert (x['opening'], x['shift'], x['crystal']['metal']) == (4.0, None, True)
    assert dot_levels.headline(x) == 'gap 4.00 eV'
    x = dot_levels.view(job, result(job, e=(-1.0, 0.0, 0.0, 1.0)))
    assert x['metal'] and dot_levels.headline(x) == 'no gap'


def test_strength_of_a_step():
    """An electron on a spring takes up all of the strength in its first step: d^2 = 3 hbar^2 / (2 m E) summed over the directions, f = 1. With two electrons f = 2,
    and the area under the cross-section is pi e^2 h / (2 pi m c) / (2 eps0) for each of them."""
    E = 2.0
    square = 3 * units._hbar**2 / (2 * units._me * E * units._e) * 1e20
    job = request()
    x = dot_levels.view(job, result(job, e=(-9.0, 0.0, E, 9.0), dipoles=[{'square': [[0, 0], [square, 0]]}]))[
        'light'
    ]
    assert x['first_strength'] == pytest.approx(2, rel=1e-6)
    assert x['first'] == x['bright'] == pytest.approx(E)
    area = np.trapezoid(x['section'], x['w'])
    each = units._e * units._hplanck / (4 * units._me * units._c * units._eps0) * 1e20
    assert area == pytest.approx(2 * each, rel=1e-3)


def test_levels_with_spin_orbit_coupling_absorb_the_same_light():
    """Where the coupling is switched on but has no effect, every level stands there twice with one electron in each: the same cross-section."""
    job, square = request(), [[0.1, 0.2], [0.3, 0.4]]
    r = result(job, dipoles=[{'square': square}])
    plain, level = dot_levels.view(job, r)['light'], r['dots']['levels'][0]
    r['dots']['levels_soc'] = {
        'first': 2 * level['first'],
        'filled': 2 * level['filled'],
        'e': np.repeat(level['e'], 2).tolist(),
    }
    r['dots']['dipoles_soc'] = [{'square': np.kron(square, np.eye(2)).tolist()}]
    r['gap_soc'] = r['gap']
    del r['dots']['dipoles']
    found = dot_levels.view(job, r)['light']
    assert set(found) == set(plain)
    for name, value in plain.items():
        assert found[name] == pytest.approx(value, abs=2e-6), name


def test_a_dark_gap_is_said():
    job = request()
    r = result(job, dipoles=[{'square': [[0.5, 0.5], [0, 0.5]]}])
    extra = {}
    items = {i['label']: i for s in dot_levels.sections(job, r, extra) for i in s['items']}
    assert items['Light is absorbed from']['value'] == pytest.approx(5.0)
    assert 'almost no light' in items['Light is absorbed from']['note']


@pytest.mark.parametrize('film, neighbours', [('square', 4), ('hexagonal', 6)])
def test_coupling_from_the_width_of_the_bands(film, neighbours):
    """Bands of a film with one level per dot, in which electrons hop to the next dot with energy t."""
    job = request(film=film)
    cell = np.array(job['structure']['cell'])
    k = np.stack(np.meshgrid(*[np.linspace(0, 1, 60, endpoint=False)] * 2), axis=-1).reshape(-1, 2)
    steps = {4: [(1, 0), (0, 1)], 6: [(1, 0), (0, 1), (1, 1)]}[neighbours]
    lengths = [np.linalg.norm(np.array(s) @ cell[:2]) for s in steps]
    assert np.ptp(lengths) < 1e-6  # these are the nearest neighbours
    wave = 2 * sum(np.cos(2 * np.pi * k @ np.array(s)) for s in steps)
    e = np.c_[-5 + 0.01 * wave, -1 - 0.03 * wave]
    bands = {'x': list(range(len(e))), 'ticks': [], 'first': 0, 'filled': [1], 'e': [e.tolist()]}
    r = result(job, e=e[0], filled=1, bands=bands)
    r['gap_path'] = edges(e[:, 0].max(), e[:, 1].min())
    x = dot_levels.view(job, r)
    assert x['bands']['coupling'] == pytest.approx({'filled': 0.01, 'empty': 0.03}, rel=1e-6)
    assert x['gap'] == pytest.approx(e[:, 1].min() - e[:, 0].max())


def test_states_on_the_surface():
    job = request(width=10)
    r = result(job)
    even = 1 - job['extra']['info']['zones'].count(0) / len(job['structure']['atoms'])
    r['dots']['levels'][0]['zones'] = [[1, 0, 0], [0.05, 0.9, 0.05], [0.5, 0.4, 0.1], [1, 0, 0]]
    x = dot_levels.view(job, r)
    assert x['traps'] == pytest.approx({'even': even, 'filled': 0.95, 'empty': 0.5})


def test_bonds_against_the_crystal():
    job = request()
    r = result(job)
    at = S.from_dict(job['structure'])
    r['positions'] = (1.02 * at.positions).tolist()
    assert dot_levels.view(job, r)['bond'] == pytest.approx(0.02)


def told(job, r):
    extra, said = {}, {}
    dot_levels.sections(job, r, extra)
    dot_levels.trust(job, r, extra, lambda level, title, text: said.update({title: (level, text)}))
    return said


def test_a_faint_line_does_not_count():
    """Si10H16 takes up a fortieth of the light at its gap of what it does 0.3 eV higher: nobody would call that its onset."""
    job = request()
    r = result(job, dipoles=[{'square': [[0.5, 0.5], [0.0125, 0.5]]}])
    assert dot_levels.view(job, r)['light']['bright'] == pytest.approx(5.0)


def test_what_the_page_warns_of():
    job = request(options={'levels': 'orbitals', 'relax': False})
    said = told(job, result(job))
    assert {'Levels from atomic orbitals', 'Atoms at their old places', 'What light sees is lower'} <= set(
        said
    )
    assert 'Open surface' not in said
    job = request()
    pushed = {**result(job), 'forces': [[0, 0, 0.17]], 'relaxed': True}
    assert 'Relaxed with atomic orbitals' in told(job, pushed)
    assert 'Relaxed with atomic orbitals' not in told(job, {**pushed, 'forces': [[0, 0, 0.01]]})
    waves = request(options={'relax_in': 'waves'})
    assert 'Relaxed with atomic orbitals' not in told(waves, pushed)
    bare = request(closing='none')
    assert 'Open surface' in told(bare, result(bare))
    flake = request(SHEET, centre=0, params={'spin': False})
    assert 'Electrons without a partner' in told(flake, {**result(flake), 'positions': None})


def test_every_number_can_be_taken_along():
    job = request()
    extra, T = {}, {}
    r = result(job, dipoles=[{'square': [[0.5, 0.5], [0.5, 0.5]]}])
    assert [s['id'] for s in dot_levels.sections(job, r, extra)] == ['dots', 'dot_size']
    dot_levels.tables(lambda *v: ','.join(str(x) for x in v), T, extra)
    assert T['dot_levels'].splitlines()[:2] == ['energy_eV,filled,inside,surface,closing', '-1.0,1,0.6,0.4,0']
    assert T['dot_absorption'].splitlines()[0] == 'energy_eV,cross_section_A2'
    assert len(T['dot_levels'].splitlines()) == 5


# ---------------------------------------------------------------- the calculation
def test_the_script_of_a_dot():
    text = gpaw.build(request())['files']['calc.py']
    compile(text, 'calc.py', 'exec')
    assert "RELAX, LEVELS = 'orbitals', 'waves'" in text
    assert 'class Steps' in text and 'Bands of the film' not in text and 'finite momentum' not in text
    film = gpaw.build(request(film='hexagonal', options={'relax': False}))['files']['calc.py']
    assert 'Bands of the film' in film and 'class Steps' not in film and 'downhill' not in film


def test_light_and_steps_with_spin_orbit_coupling():
    """Both use the levels with the coupling where the run has them."""
    for soc in (False, True):
        text = gpaw.build(request(params={'soc': soc}, options={'scatter': True}))['files']['calc.py']
        compile(text, 'calc.py', 'exec')
        assert ('class Mixtures' in text) == soc
        assert ("windows, ladders, tops = [found['levels_soc']]" in text) == soc
        assert ('windows, ladders, tops = states' in text) != soc


def test_bands_of_a_film_with_spin_orbit_coupling():
    film = gpaw.build(request(film='square', params={'soc': True}))['files']['calc.py']
    compile(film, 'calc.py', 'exec')
    assert 'spin_orbit(film)' in film
    assert 'spin_orbit(film)' not in gpaw.build(request(film='square'))['files']['calc.py']


def test_the_gap_that_counts():
    """With spin-orbit coupling where there is any; and in a film the smaller one of the grid and of the path."""
    a, b, c, d = ({'metal': False, 'gap': g} for g in (1.0, 0.9, 0.7, 0.6))
    assert dot_levels._gaps({'gap': a}) == (a, a)
    assert dot_levels._gaps({'gap': a, 'gap_path': b}) == (b, b)
    # Runs from before the bands had the coupling
    assert dot_levels._gaps({'gap': a, 'gap_path': b, 'gap_soc': c}) == (b, c)
    assert dot_levels._gaps({'gap': a, 'gap_path_scalar': b, 'gap_soc': c, 'gap_path': d}) == (b, d)
    assert dot_levels._gaps({'gap': a, 'gap_path': {'metal': True, 'gap': -0.1}})[1]['metal']


def test_exact_exchange_at_the_ends_of_the_bands_only():
    """Every momentum with exact exchange costs as much as a step of the ground state, so PBE looks for the two that matter."""
    texts = {}
    for functional in ('PBE', 'HSE06'):
        job = request()
        job['params']['functional'] = functional
        texts[functional] = gpaw.build(job)['files']['calc.py']
    for text in texts.values():
        compile(text, 'calc.py', 'exec')
    assert ['scout' in texts[f] for f in texts] == [False, True]
    # only the hybrid needs the function that carries its exchange to other momenta; PBE must not go through it
    assert 'follow(kpts=also' in texts['HSE06'] and 'fixed_density(scout' not in texts['HSE06']
    assert 'fixed_density(calc, kpts=also' in texts['HSE06']


def test_an_odd_electron_stays_out_of_the_crystal():
    """The flake C13H9 has one electron without a partner. The crystal has none, and must not be told to keep one."""
    job = request(SHEET, centre=0)
    assert job['params']['spin'] and job['params']['unpaired'] == 1
    text = gpaw.build(job)['files']['calc.py']
    crystal, dot = text.index('crystal = Atoms'), text.index('atoms = Atoms')
    given = text[dot:].split('atoms.set_initial_magnetic_moments(')[1].split(')')[0]
    assert sum(json.loads(given)) == pytest.approx(1, abs=1e-9)
    assert 'magnetic_moments' not in text[crystal : text.index('CRYSTAL_KPTS')]
    assert 'occupations=FermiDirac(SMEARING))' in text


def test_large_dots_change_to_orbitals():
    small, large = request(), request(width=18)
    assert gpaw_dots.plan(small)['levels'] == 'waves'
    assert gpaw_dots.plan(large)['levels'] == 'orbitals'
    assert gpaw_dots.plan(request(options={'levels': 'orbitals'}))['levels'] == 'orbitals'


def test_heavy_atoms_couple_spin_and_orbit():
    pbs = bulk('PbS', 'rocksalt', a=5.936)
    job = request(pbs, width=8)
    assert job['params']['soc']
    text = gpaw.build(job)['files']['calc.py']
    assert 'levels_soc' in text and "reference['gap_soc']" in text


def test_the_methods_paragraph():
    job = request()
    text = json.dumps(report.SAY['dots'](job['params'], {}, {}, {}, job))
    assert 'Si10' in text and 'atomic orbitals' in text and 'plane waves up to 400 eV' in text


def test_times_grow_with_the_dot():
    def seconds(**kw):
        return estimates.estimate(request(**kw), 4)['seconds']

    small = seconds()
    assert 40 < small < 600
    assert seconds(options={'levels': 'orbitals'}) < small < seconds(width=12)


# ---------------------------------------------------------------- the page
def test_the_builder_answers():
    d = server_tools.tool('dots', {'structure': S.to_dict(SI), 'width': 12, 'film': 'square', 'centre': ''})
    assert d['extra']['info']['core'] == 'Si35' and d['kpts'][2] == 1 < d['kpts'][0]
    assert len(d['view']['atoms']) == 9 * d['info']['natoms']
    assert {'sphere', 'cube', 'octahedron'} <= {s['id'] for s in d['shapes']}
    assert d['centres'][:1] == ['on Si']


def test_one_layer_of_a_layered_crystal():
    graphite = bulk('C', 'hcp', a=2.46, c=6.70)
    graphite = S.from_dict(
        {
            'cell': graphite.cell[:].tolist(),
            'atoms': [
                ['C', 0, 0, 0.25],
                ['C', 0, 0, 0.75],
                ['C', 1 / 3, 2 / 3, 0.25],
                ['C', 2 / 3, 1 / 3, 0.75],
            ],
        }
    )
    d = server_tools.tool('dots', {'structure': S.to_dict(graphite), 'width': 12, 'layer': True})
    assert np.ptp([a[3] for a in d['structure']['atoms']]) < 1e-6


def functions(text, *names):
    """These functions of a job script, ready to be called."""
    tree = ast.parse(text)
    tree.body = [f for f in tree.body if isinstance(f, ast.FunctionDef) and f.name in names]
    space = {'np': np, 'itertools': itertools, 'cKDTree': cKDTree, 'covalent_radii': covalent_radii}
    exec(compile(tree, 'calc.py', 'exec'), space)
    return [space[n] for n in names]


def test_every_point_belongs_to_the_nearest_atom():
    zero, owners = functions(gpaw.build(request(film='square'))['files']['calc.py'], 'zero', 'owners')
    assert zero([(0.5, 0.5, 0), (0, 0.5, 0), (0, 0, 0), (0.5, 0, 0)]) == 2
    # hydrogen next to the border of the cell, so that its share goes on at the other end, and silicon, which reaches further
    at = Atoms('HSi', positions=[(0.1, 2, 2), (4, 2, 2)], cell=[8, 4, 4], pbc=True)
    own = owners(at, (80, 4, 4)).reshape(80, 4, 4)[:, 2, 2]
    border = covalent_radii[1] - covalent_radii[14]
    x = np.arange(80) * 0.1
    toward = np.minimum(abs(x - 0.1), 8 - abs(x - 0.1)) - abs(x - 4)  # nearer to hydrogen where negative
    clear = abs(toward - border) > 0.05
    assert (own[clear] == (toward > border)[clear]).all()


# ---------------------------------------------------------------- wider dots
def test_directions_average_exactly():
    v, w = gpaw_dots.directions()
    x, y, z = v.T
    assert np.allclose(np.linalg.norm(v, axis=1), 1)
    means = [w.sum(), w @ x**2, w @ x**4, w @ (x**2 * y**2), w @ x**6, w @ (x**2 * y**2 * z**2), w @ (x * y)]
    assert means == pytest.approx([1, 1 / 3, 1 / 5, 1 / 15, 1 / 7, 1 / 105, 0], abs=1e-12)
    up = np.array([1, 2, 3]) / np.sqrt(14)
    v, w = gpaw_dots.directions(up)
    assert np.allclose(v @ up, 0) and w.sum() == pytest.approx(1)
    assert np.allclose(np.einsum('i,ij,ik', w, v, v), (np.eye(3) - np.outer(up, up)) / 2)


@pytest.mark.parametrize('flat', [False, True])
def test_a_box_with_soft_walls_is_found_again(flat):
    """Bands that are parabolas, and a dot whose electrons reach 1.5 A past its atoms: the model must give the levels of round boxes back."""
    job = request(SHEET, centre=0) if flat else request()
    job['extra']['info']['gap_exp'] = 2.0
    zero = 2.404825557695773 if flat else np.pi  # where the lowest wave of a circle and of a ball is zero
    mass = 0.2

    def pays(width):
        return units._hbar**2 * (2 * zero / (width * 1e-10)) ** 2 / (2 * mass * units._me * units._e)

    own = dot_levels.across(job)
    q = np.array([0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 1.0]) * 2 * zero / own
    e = pays(2 * zero / q)
    crystal = {'spheres': {'momentum': q.tolist(), 'filled': (0.3 * e).tolist(), 'empty': (0.7 * e).tolist()}}
    x = dot_levels._wider(job, {'crystal': crystal}, pays(own + 3), 1.0)
    assert x['spill'] == pytest.approx(1.5, abs=1e-6)
    assert x['width'][0] == pytest.approx(own, abs=1e-3) and x['width'][-1] == 100
    assert x['gap'] == pytest.approx(1 + pays(np.array(x['width']) + 3), abs=2e-3)
    assert x['measured'][-1] - x['gap'][-1] == pytest.approx(1.0, abs=2e-4)
    # no width of the box gives a gap this large, or only one that has little to do with the dot
    assert dot_levels._wider(job, {'crystal': crystal}, 1.2 * pays(own), 1.0) is None
    assert dot_levels._wider(job, {'crystal': crystal}, pays(own + 10), 1.0) is None
    assert dot_levels._wider(job, {'crystal': {}}, 1.0, 1.0) is None
    # a box without soft walls
    assert dot_levels._boxed(job, {'crystal': crystal}) == pytest.approx(pays(own), rel=1e-6)
    assert dot_levels._boxed(job, {'crystal': {}}) is None


def test_a_dot_that_is_not_a_box_says_so():
    """The gap of Pb16S16 opens by 1.25 eV, and the bands of the crystal ask for 3.28 eV."""
    job = request()
    r = result(job)
    q = dot_levels.momentum(dot_levels.across(job)) * np.array([0.1, 0.2, 0.35, 0.5, 0.65, 0.8, 1.0])
    opening = dot_levels.view(job, r)['opening']
    told_by = {}
    for times in (1.5, 30):  # how much more than the opening a box as large as the dot would cost
        e = times * opening * (q / q[-1]) ** 2 / 2
        r['dots']['crystal']['spheres'] = {'momentum': q.tolist(), 'filled': e.tolist(), 'empty': e.tolist()}
        told_by[times] = told(job, r).get('No curve for wider dots')
    assert told_by[1.5] is None
    level, text = told_by[30]
    assert level == 'info' and f'{opening:+.2f} eV' in text and f'{30 * opening:+.2f} eV' in text


def test_the_width_of_a_dot():
    """Si10H16 takes ten atoms out of the crystal, C13H9 thirteen out of the sheet."""
    ball, flake = request(), request(SHEET, centre=0)
    n = ball['extra']['info']['inner']
    assert np.pi / 6 * dot_levels.across(ball) ** 3 == pytest.approx(n * 5.43**3 / 8, rel=1e-3)
    n = flake['extra']['info']['inner']
    cell = SHEET.cell[:]
    assert np.pi / 4 * dot_levels.across(flake) ** 2 == pytest.approx(
        n * np.linalg.norm(np.cross(cell[0], cell[1])) / 2, rel=1e-3
    )


def test_other_dots_of_the_same_crystal(monkeypatch, tmp_path):
    """Only finished single dots of this crystal, computed in the same way, belong into one picture of gap against width."""
    monkeypatch.setattr(config, 'JOBS', str(tmp_path))
    monkeypatch.setattr(config, 'EXAMPLES', str(tmp_path / 'none'))

    def keep(name, job, r, status='done'):
        (tmp_path / name).mkdir()
        for file, x in (
            ('job', {**job, 'id': name, 'name': name}),
            ('results', r),
            ('state', {'status': status}),
        ):
            (tmp_path / name / f'{file}.json').write_text(json.dumps(x), encoding='utf-8')

    wide = request(width=10)
    keep('wide', wide, result(wide, e=(-6.0, -5.0, -2.0, 0.0)))
    small = request()
    keep('small', small, result(small))
    for name, job in (
        ('other-functional', request(params={'functional': 'PBEsol'})),
        ('with-spin-orbit', request(params={'soc': True})),
        ('orbitals', request(options={'levels': 'orbitals'})),
        ('film', request(film='square')),
        ('other-crystal', request(bulk('Si', a=5.7))),
        ('germanium', request(bulk('Ge', a=5.66))),
    ):
        keep(name, job, result(job))
    keep('stopped', wide, result(wide), 'stopped')
    keep('metal', small, result(small, e=(-6.0, -5.0, -5.0, 0.0)))
    found = run_pages.other_dots({**small, 'id': 'this one'})
    assert [(x['id'], x['gap']) for x in found] == [('small', 4.0), ('wide', 3.0)]
    assert found[1]['width'] == pytest.approx(dot_levels.across(wide))
    assert [x['id'] for x in run_pages.other_dots({**small, 'id': 'small'})] == ['wide']


def test_the_script_looks_around_the_edges():
    text = gpaw.build(request(params={'soc': True}))['files']['calc.py']
    compile(text, 'calc.py', 'exec')
    assert (
        text.index("reference['gap_soc'] =")
        < text.index("reference['spheres'] =")
        < text.index("save(dots={'crystal'")
    )


@pytest.mark.parametrize(
    'crystal, edge, most',
    [
        (SI, [0.425, 0, 0.425], 80),
        (SI, [0.5, 0.5, 0.5], 110),
        (bulk('CdSe', 'wurtzite', a=4.3, c=7.0), [0, 0, 0], 130),
        (SHEET, [1 / 3, 1 / 3, 0], 60),
    ],
    ids=['valley of silicon', 'corner', 'wurtzite', 'single layer'],
)
def test_symmetry_saves_momenta_and_changes_nothing(crystal, edge, most):
    """Bands made of waves over the symmetric stars of the lattice: the mean over the momenta kept is that over all of them."""
    turns = np.array(gpaw_dots.symmetry(crystal, False, False))
    seeds = [[1, 0, 0], [2, 1, 0], [1, 1, 1], [0, 2, 1]]
    stars = [np.unique([r @ s for r in turns], axis=0) for s in seeds]

    def bands(k):
        waves = [np.cos(2 * np.pi * np.array(k) @ s.T).mean(axis=1) for s in stars]
        return np.array([waves[0] + 0.3 * waves[2], 5 - waves[1] + 0.4 * waves[2] - 0.2 * waves[3]]).T

    asked = []

    class Calculator:
        def fixed_density(self, kpts, **kw):
            asked.extend(kpts)
            return self

    job = request(crystal)
    scope = {
        'np': np,
        'crystal': crystal,
        'calc': Calculator(),
        'show': 2,
        'SETTLED': 1e-6,
        'count': 2,
        'spins': 1,
        'eigenvalues': lambda _: (bands(asked)[None], asked),
        'reference': {'gap': {'metal': False, 'k_vbm': [0, 0, 0], 'k_cbm': edge}},
    }
    exec(gpaw_dots.spheres(job, crystal, turns), scope)
    found = scope['reference']['spheres']
    assert len(asked) <= most
    flat = S.vacuum_axis(crystal)
    normal = None if flat is None else np.cross(crystal.cell[flat - 1], crystal.cell[flat - 2])
    v, w = gpaw_dots.directions(normal)
    to_fractions = np.linalg.inv(2 * np.pi * crystal.cell.reciprocal())
    for q, down, up in zip(*found.values()):
        for centre, band, cost in (([0, 0, 0], 0, -down), (edge, 1, up)):
            all_of_them = bands(centre + q * v @ to_fractions)[:, band]
            assert w @ all_of_them - bands([centre])[0, band] == pytest.approx(cost, abs=1e-10)


def test_a_magnetic_order_leaves_little_symmetry():
    assert len(gpaw_dots.symmetry(SI, False, True)) == 48
    assert np.trace(gpaw_dots.symmetry(SI, True, False), axis1=1, axis2=2).tolist() == [3, -3]
    assert np.trace(gpaw_dots.symmetry(SI, True, True), axis1=1, axis2=2).tolist() == [3]


@pytest.mark.parametrize('functional', ['PBE', 'HSE06', 'r2SCAN', 'TPSS'])
def test_which_functionals_need_plane_waves(functional):
    """GPAW 26.11 stops with NotImplementedError for r2SCAN with atomic orbitals, in the density of kinetic energy, and has no exact exchange there."""
    needs = functional != 'PBE'
    job = request(params={'functional': functional})
    assert gpaw_dots.plan(job)['relax'] == ('waves' if needs else 'orbitals')
    at = S.from_dict(job['structure'])
    for choice in ({'levels': 'orbitals'}, {'relax_in': 'orbitals'}):
        said = advisor.validate(at, {**job['params'], 'options': choice}, 'dots')
        assert any('needs plane waves here' in x['text'] for x in said) == needs
    assert not advisor.validate(at, job['params'], 'dots')
