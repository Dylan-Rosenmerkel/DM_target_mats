"""What people add themselves: formulas, interactions, functionals and calculations."""

import os

import numpy as np
import pytest
from ase.build import bulk

from studio import (
    advisor,
    config,
    dm,
    interactions,
    own,
    own_calculations,
    own_functionals,
    support,
    workflow,
)
from studio import methods as M
from studio import structures as S
from studio.formula import Formula, FormulaError

ESTIMATE = {'structure': S.to_dict(bulk('Si', a=5.43)), 'gap': 1.17, 'name': 'Si'}


@pytest.fixture(autouse=True)
def folder(tmp_path, monkeypatch):
    monkeypatch.setattr(config, 'WORK', str(tmp_path))


# ---------------------------------------------------------------- formulas
def test_formula_reads_common_spellings():
    f = Formula('g_χ·g_e/(q² + m^2)')
    assert f.names == ['g_χ', 'g_e', 'q', 'm']
    assert f(g_χ=2, g_e=3, q=np.array([1.0, 2.0]), m=1) == pytest.approx([3, 1.2])


@pytest.mark.parametrize(
    'text',
    [
        '',
        'g q',
        'g(q)',
        '1 +',
        'g.x',
        'sqrt',
        "__import__('os').system('ls')",
        '[1][0]',
        'g if q else 1',
        'lambda: 1',
        '"a"',
    ],
)
def test_formula_refuses_what_is_no_arithmetic(text):
    with pytest.raises(FormulaError):
        Formula(text)


def test_units():
    units = {'q': 1, 'M': 1}
    assert Formula('g/(q^2 + M^2)').power(units) == -2
    assert Formula('exp(-q^2/M^2)/sqrt(q)').power(units) == -0.5
    assert Formula('0 + q').power(units) == 1
    for wrong in ('q + 1', 'exp(q)', 'M^(q/M)', 'g^q'):
        with pytest.raises(FormulaError):
            Formula(wrong).power(units)


# ---------------------------------------------------------------- interactions
def interaction(**kw):
    return own.store('model', interactions.model({'name': 'Test', **kw}))


def rates(model, **params):
    return dm.run({'model': model, 'source': ESTIMATE, 'params': params})


@pytest.mark.parametrize(
    'builtin, given, entry',
    [
        (
            'scalar',
            {'g_chi': 0.1, 'g_e': 1e-9, 'm_med': 2e3},
            {'formula': 'g_chi*g_e/(q^2 + m_med^2)', 'params': [{'id': 'm_med', 'unit': 'eV', 'default': 1}]},
        ),
        (
            'edm',
            {'d': 1e-20},
            {'formula': 'd*e/q', 'params': [{'id': 'd', 'unit': 'e cm', 'default': 1e-20}]},
        ),
        ('absorb_vector', {'kappa': 1e-15}, {'channel': 'absorption', 'formula': 'kappa'}),
        (
            'absorb_alp',
            {'gae': 1e-13},
            {'channel': 'absorption', 'formula': 'gae*sqrt(3)*w/(2*m_e*e)', 'bare': True},
        ),
    ],
)
def test_a_typed_formula_gives_the_rate_of_the_built_in_model(builtin, given, entry):
    mine = interaction(**{'channel': 'electron', **entry})
    a, b = rates(mine['id'], **given), rates(builtin, **given)
    assert np.array(a['rate'], float) == pytest.approx(np.array(b['rate'], float), rel=1e-10)


def test_formula_with_the_dark_matter_mass():
    """A strength in proportion to the mass multiplies the rate by its square."""
    a = interaction(
        name='flat', channel='electron', formula='g/M^2', params=[{'id': 'M', 'unit': 'MeV', 'default': 3}]
    )
    b = interaction(
        name='mass',
        channel='electron',
        formula='g/M^2*m/M',
        params=[{'id': 'M', 'unit': 'MeV', 'default': 3}],
    )
    x, y = rates(a['id']), rates(b['id'])
    ratio = np.array(y['rate']) / np.array(x['rate'])
    assert ratio == pytest.approx((np.array(x['masses']) / 3e6) ** 2, rel=1e-9)


@pytest.mark.parametrize(
    'entry',
    [
        {'formula': 'g/q'},  # wrong unit
        {'formula': 'g/q^2', 'acts': 'spin'},
        {'formula': 'g/q^2', 'name': ' '},
        {
            'formula': 'g/(q^2 - M^2)',
            'params': [{'id': 'g', 'default': 0}, {'id': 'M', 'unit': 'eV', 'default': 1}],
        },  # zero
        {'formula': 'g/q^2', 'params': [{'id': 'g', 'default': 'x'}]},
        {'formula': 'g/q^2', 'channel': 'gravity'},
        {
            'formula': 'g*(q^2 - (alpha*m_e)^2)/m^4'
        },  # nothing left at the momentum that the cross section refers to
    ],
)
def test_interactions_that_cannot_be_used_are_refused(entry):
    with pytest.raises(ValueError):
        interactions.model({'name': 'Test', 'channel': 'electron', **entry})


# ---------------------------------------------------------------- functionals
PBE = {
    'name': 'My PBE',
    'kind': 'formula',
    'formula': '1 + kappa - kappa/(1 + mu*s^2/kappa)',
    'params': [{'id': 'kappa', 'default': 0.804}, {'id': 'mu', 'default': 0.2195149727645171}],
    'correlation': 'GGA_C_PBE',
}
SUM = {'name': 'Parts', 'kind': 'sum', 'parts': [['GGA_X_PBE', 1], ['GGA_C_PBE', 1]]}
SHARE = {'name': 'HSE 30', 'kind': 'hybrid', 'base': 'HSE06', 'fraction': 0.3}


def functional(entry):
    return own.store('functional', own_functionals.define(entry))['id']


def kernel(entry):
    """The functional as the job script defines it."""
    pytest.importorskip('gpaw')
    from gpaw.xc.kernel import XCKernel
    from gpaw.xc.libxc import LibXC

    from studio.engines import gpaw_own

    text = gpaw_own.preamble(own_functionals.row(dict(own_functionals.define(entry), id='own-x')))
    names = {'XCKernel': XCKernel, 'LibXC': LibXC, 'np': np}
    exec(text.split('def teach')[0], names)
    return names['Own']('OWN'), LibXC


@pytest.mark.parametrize('spins', [1, 2])
@pytest.mark.parametrize('entry', [PBE, SUM], ids=['formula', 'sum'])
def test_a_functional_that_is_pbe_gives_pbe(entry, spins):
    mine, LibXC = kernel(entry)
    rng = np.random.default_rng(1)
    n, g = rng.uniform(0.001, 1, (spins, 50)), rng.normal(size=(spins, 3, 50))
    g *= n[:, None]
    sigma = [(g[i] * g[j]).sum(0) for i in range(spins) for j in range(i, spins)]
    out = []
    for k in (mine, LibXC('PBE')):
        e, v, w = np.zeros(50), np.zeros((spins, 50)), np.zeros((len(sigma), 50))
        k.calculate(e, n, v, np.array(sigma), w)
        out.append((e, v, w))
    for a, b in zip(*out):
        assert a == pytest.approx(b, abs=1e-12)


def test_checks_of_a_factor():
    good = own_functionals.check(PBE)
    assert [c['ok'] for c in good['checks']] == [True, True, True, None]
    assert '0.2195' in good['checks'][3]['text']
    assert good['curves']['My PBE'] == pytest.approx(good['curves']['PBE'], abs=1e-12)
    high = own_functionals.check(
        {**PBE, 'params': [{'id': 'kappa', 'default': 1.5}, {'id': 'mu', 'default': 0.2}]}
    )
    assert high['checks'][1]['ok'] is False
    assert own_functionals.check({**PBE, 'formula': '1.1 + 0*s'})['checks'][0]['ok'] is False
    assert [c['ok'] for c in own_functionals.check({**SUM, 'parts': [['GGA_X_PBE', 1]]})['checks']] == [
        True,
        False,
    ]


@pytest.mark.parametrize(
    'entry',
    [
        {**PBE, 'formula': '1 + s'},  # a slope at s = 0
        {**PBE, 'formula': '1/(1 - s^2)'},  # infinite
        {**PBE, 'formula': '1/(1.0131 - s^2)'},
        {**PBE, 'formula': '1 + abs(s^2)'},
        {**PBE, 'formula': '1 + np*s^2'},
        {**PBE, 'correlation': 'GGA_X_PBE'},
        {**PBE, 'correlation': 'MGGA_C_R2SCAN'},
        {**SUM, 'parts': []},
        {**SUM, 'parts': [['GGA_X_PBE', 1], ['GGA_X_PBE', 1]]},
        {**SUM, 'parts': [['nonsense', 1]]},
        {**SUM, 'parts': [['HYB_GGA_XC_B3LYP', 1]]},
        {**SHARE, 'fraction': 0},
        {**SHARE, 'fraction': None},
        {**SHARE, 'base': 'B3LYP'},
        {**SHARE, 'name': ''},
    ],
)
def test_functionals_that_cannot_be_used_are_refused(entry):
    with pytest.raises(ValueError):
        own_functionals.define(entry)


def test_where_they_can_be_used():
    a, b, c = (M.functional(functional(x)) for x in (PBE, SUM, SHARE))
    assert (a['gpaw'], a['qe']) == ('OWN', None)
    assert b['qe'] == 'libxc'
    assert (
        M.functional(functional({**SUM, 'name': 'Weights', 'parts': [['GGA_X_PBE', 0.9], ['GGA_C_PBE', 1]]}))[
            'qe'
        ]
        is None
    )
    assert (c['gpaw'], c['qe'], c['hybrid']) == ('HSE06', 'hse', True)
    assert support.possible(a, 'bands') == ['gpaw']
    assert set(support.possible(c, 'scf')) == {'gpaw', 'qe'}
    assert support.possible(c, 'transport') == []
    at = bulk('Si', a=5.43)
    advice = advisor.advise(at, 'scf', 'quick', 1.17)
    assert advice['functionals'][c['id']]['fit'] == 'ok'
    p = {**advice['params'], 'functional': c['id'], 'engine': 'qe', 'ecut': 400}
    assert not [x for x in advisor.validate(at, p, 'scf') if x['level'] == 'error']


def request(f, engine='gpaw', goal='scf', **kw):
    at = bulk('Si', a=5.43)
    p = {
        **advisor.advise(at, goal if goal in ('scf', 'bands') else 'scf', 'quick', 1.17)['params'],
        'functional': f,
        'engine': engine,
    }
    return {'goal': goal, 'structure': S.to_dict(at), 'params': p, 'expert': True, **kw}


def test_scripts():
    share = functional(SHARE)
    job, b = workflow.prepare(request(share))
    text = b['files']['calc.py']
    compile(text, 'calc.py', 'exec')
    assert "XC = 'HSE06'" in text and 'use_share(0.3)' in text
    job, b = workflow.prepare(request(share, 'qe'))
    assert 'exx_fraction = 0.3' in ' '.join(b['files']['scf.in'].split())
    for x in (PBE, SUM):
        text = workflow.prepare(request(functional(x)))[1]['files']['calc.py']
        compile(text, 'calc.py', 'exec')
        assert "XC = 'OWN'" in text and "use_datasets('PBE')" in text


def test_a_run_keeps_its_functional():
    i = functional(SHARE)
    job, _ = workflow.prepare(request(i))
    own.remove('functional', i)
    assert M.functional_of(job['params'])['name'] == 'HSE 30'
    again, _ = workflow.prepare(
        {'goal': 'scf', 'structure': job['structure'], 'params': job['params'], 'expert': True}
    )
    assert again['params']['own'] == job['params']['own']


def test_entries_are_files():
    i = functional(SHARE)
    assert i == 'own-hse-30' and [r['id'] for r in own.records('functional')] == [i]
    with pytest.raises(ValueError, match='already'):
        functional(SHARE)
    r = own.store('functional', own_functionals.define({**SHARE, 'name': 'Other'}), replaces=i)
    assert [x['id'] for x in own.records('functional')] == [r['id']] == ['own-other']
    with pytest.raises(ValueError):
        own.path('functional', '../../job')


def test_files_from_elsewhere():
    """A file that was damaged or changed by hand is named with the reason, and disturbs nothing else."""
    functional(SHARE)
    files = {
        'functional': {
            'cut': '{',
            'list': '[1]',
            'parts': '{"name": "a", "kind": "sum", "parts": 3}',
            'share': '{"name": "a", "kind": "hybrid", "base": "HSE06", "fraction": 3}',
        },
        'model': {
            'unit': '{"name": "a", "channel": "electron", "formula": "g/q"}',
            'params': '{"name": "a", "channel": "electron", "formula": "g/q^2", "params": [1]}',
        },
    }
    for kind, L in files.items():
        os.makedirs(own.folder(kind), exist_ok=True)
        for name, text in L.items():
            with open(own.path(kind, 'own-' + name), 'w') as f:
                f.write(text)
    m = own.menus()
    assert [f['id'] for f in m['functionals'] if f.get('own')] == ['own-hse-30'] and not [
        x for x in m['models'] if x.get('own')
    ]
    assert set(m['broken']) == {f'own-{n}.json' for L in files.values() for n in L}
    assert 'between 0 and 1' in m['broken']['own-share.json'] and 'eV^-1' in m['broken']['own-unit.json']


# ---------------------------------------------------------------- calculations
TEXT = own_calculations.TEMPLATE.format(name='Gap under strain', what='How the gap changes.')


def test_a_calculation_is_read_without_running_it():
    x = own_calculations.read(
        '"""Name\n\nWhat it does.\n"""\nraise SystemExit\nOPTIONS = {"n": 3}\n\ndef run(a, b, c, d):\n    return {}\n'
    )
    assert x == {
        'name': 'Name',
        'what': 'What it does.',
        'runs': 1,
        'options': {'n': {'name': 'N', 'value': 3, 'help': ''}},
    }
    assert own_calculations.read(TEXT)['runs'] == 5


@pytest.mark.parametrize(
    'text, reason',
    [
        ('def run(', 'Line 1'),
        ('def run(a, b, c, d):\n    return {}', 'triple quotes'),
        ('"""A"""', 'function run'),
        ('"""A"""\ndef run(a):\n    return {}', 'four arguments'),
        ('"""A"""\ndef run(a, b, c, d):\n    pass', 'must return'),
        ('"""A"""\nOPTIONS = {"n": open("x")}\ndef run(a, b, c, d):\n    return {}', 'Line 2'),
        (
            '"""A"""\nOPTIONS = {"n": {"value": 1, "choices": [2]}}\ndef run(a, b, c, d):\n    return {}',
            'choices',
        ),
    ],
)
def test_what_is_wrong_with_a_file(text, reason):
    with pytest.raises(ValueError, match=reason):
        own_calculations.read(text)


def test_options_keep_their_kind():
    o = own_calculations.read(TEXT)['options']
    assert own_calculations.chosen(o, {'points': 7.0, 'largest': '3'}) == {'points': 7, 'largest': 3.0}
    assert own_calculations.chosen(o, {}) == {'points': 5, 'largest': 2.0}
    with pytest.raises(ValueError, match='number'):
        own_calculations.chosen(o, {'points': 'many'})


def test_a_calculation_becomes_a_question():
    i = own_calculations.store(TEXT)['id']
    assert i == 'own_gap_under_strain' and M.goal(i)['name'] == 'Gap under strain'
    r = request('PBE', goal=i)
    r['params']['options'] = {'points': 3}
    job, b = workflow.prepare({**r, 'expert': False})
    assert (
        b['files']['calculation.py'].startswith('"""Gap under strain') and job['title'] == 'Gap under strain'
    )
    compile(b['files']['calc.py'], 'calc.py', 'exec')
    assert "OPTIONS = {'points': 3, 'largest': 2.0}" in b['files']['calc.py']
    one = workflow.estimate({**job, 'goal': 'scf'}, 1)['seconds']
    assert 2.5 * one < workflow.estimate(job, 1)['seconds'] < 5 * one
    own.remove('calculation', i, '.py')
    assert M.goal(i)['name'] == 'Your calculation'
    again, _ = workflow.prepare({**r, 'extra': job['extra']})  # the run brings its file along
    assert again['extra']['source'] == job['extra']['source']


def test_results_become_a_page():
    from studio import analysis

    r = {
        'own': {
            'numbers': [['Gap', 1.25, 'eV'], ['Kind', 'direct']],
            'curves': [
                {
                    'title': 'A',
                    'x': [0, 1],
                    'y': {'up': [1, 2], 'down': [3, 4]},
                    'xlabel': 'x, eV',
                    'ylabel': 'y',
                }
            ],
            'tables': [{'title': 'B', 'columns': ['a', 'b'], 'rows': [[1, 'x'], [2, 'y']]}],
        }
    }
    job = {
        'goal': 'own_x',
        'engine': 'gpaw',
        'title': 'Name',
        'structure': ESTIMATE['structure'],
        'params': {'functional': 'PBE'},
    }
    s = analysis.sections(job, r, '')
    first = next(x for x in s['sections'] if x['id'] == 'own')
    assert first['title'] == 'Name' and first['items'][0]['value'] == 1.25
    assert own_calculations.headline(r) == 'Gap 1.25 eV'
    T = analysis.tables(job, r, s['extra'])
    assert T['curve1'].splitlines() == ['"x, eV",up,down', '0,1,3', '1,2,4']
    assert T['table1'].splitlines() == ['a,b', '1,x', '2,y']


def test_the_script_checks_what_comes_back():
    text = own_calculations.MAIN.split('# ---- the calculation')[0]
    names = {'np': np}
    exec(text, names)
    out = names['checked'](
        {'numbers': [['a', np.float64(1), 'eV']], 'curves': [{'x': np.arange(2), 'y': [1.0, np.nan]}]}
    )
    assert out == {'numbers': [['a', 1.0, 'eV']], 'curves': [{'x': [0, 1], 'y': [1.0, None]}]}
    for bad in (None, {}, {'numbers': [['a']]}, {'numbers': [['a', 1j, '']]}, {'numbers': [['a', bulk, '']]}):
        with pytest.raises(TypeError):
            names['checked'](bad)
    with pytest.raises(ValueError, match='2 values of x but 3 of y'):
        names['checked']({'curves': [{'x': [1, 2], 'y': [1, 2, 3]}]})
