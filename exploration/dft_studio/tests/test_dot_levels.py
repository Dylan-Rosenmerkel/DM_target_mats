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

from studio import advisor, dot_levels, dots, report, server, workflow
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
    assert 'dipole_matrix_elements_from_calc(calc' in text and 'Bands of the film' not in text
    film = gpaw.build(request(film='hexagonal', options={'relax': False}))['files']['calc.py']
    assert 'Bands of the film' in film and 'dipole_matrix' not in film and 'downhill' not in film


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
        return workflow.estimate(request(**kw), 4)['seconds']

    small = seconds()
    assert 40 < small < 600
    assert seconds(options={'levels': 'orbitals'}) < small < seconds(width=12)


# ---------------------------------------------------------------- the page
def test_the_builder_answers():
    d = server.tool('dots', {'structure': S.to_dict(SI), 'width': 12, 'film': 'square', 'centre': ''})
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
    d = server.tool('dots', {'structure': S.to_dict(graphite), 'width': 12, 'layer': True})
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


def test_two_spins_and_orbitals_share_the_work_by_space():
    """GPAW 26.11 stops in dipole_matrix_elements_from_calc() when each process has atomic orbitals of one spin direction."""
    texts = [
        gpaw.build(request(SHEET, centre=0, options={'levels': way}))['files']['calc.py']
        for way in ('orbitals', 'waves')
    ]
    assert ["parallel={'kpt': 1}" in t for t in texts] == [True, False]
