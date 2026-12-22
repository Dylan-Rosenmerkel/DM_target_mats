"""Every goal, in every program that offers it, must give input files that are at least well formed."""

import json
import re

import pytest

from studio import advisor, config, workflow
from studio import methods as M
from studio import structures as S

PSEUDO_ERROR = 'No pseudopotential file'


def request(at, goal, engine, **params):
    p = advisor.advise(at, goal, 'quick', 1.0)['params']
    p.update(engine=engine, **params)
    if engine != 'gpaw':
        p['ecut'] = 700
    q = {'goal': goal, 'structure': S.to_dict(at), 'params': p, 'cores': 1, 'expert': True}
    if goal == 'slab':
        s, extra, k = workflow.surface(at, (1, 1, 1), 8, 10, True)
        q.update(structure=S.to_dict(s), extra=extra)
        p['kpts'] = k
    if goal == 'interface':
        s, extra, k, _ = workflow.junction(at, at, (0, 0, 1), (0, 0, 1), 'A', 'B', tA=6, tB=6)
        q.update(structure=S.to_dict(s), extra=extra)
        p['kpts'] = k
    if goal == 'defect':
        s, extra, k = workflow.defect(at, 'substitute', {'index': 0, 'element': 'P'}, 8)[:3]
        q.update(structure=S.to_dict(s), extra=extra)
        p['kpts'] = k
    return q


CASES = [(e['id'], g) for e in M.ENGINES for g in e['goals']]


@pytest.mark.parametrize(('engine', 'goal'), CASES)
def test_inputs_are_well_formed(si, engine, goal):
    job, build = workflow.prepare(request(si, goal, engine))
    runs = next(e['runs'] for e in M.ENGINES if e['id'] == engine)
    assert build['files'] and (build['steps'] or not runs)  # VASP: input files only
    for name, text in build['files'].items():
        if name.endswith('.py'):
            compile(text, name, 'exec')
        elif engine == 'qe' and name.endswith('.in') and '&control' in text.lower():
            # every namelist that opens is closed
            assert len(re.findall(r'(?m)^\s*&\w+', text)) == len(re.findall(r'(?m)^\s*/\s*$', text)), name
    json.dumps(job)


@pytest.mark.parametrize('f', [f['id'] for f in M.FUNCTIONALS if f.get('gpaw') and f['id'] != 'libxc'])
def test_every_functional_gives_a_gpaw_script(si, f):
    _, build = workflow.prepare(request(si, 'scf', 'gpaw', functional=f))
    compile(build['files']['calc.py'], 'calc.py', 'exec')


def test_missing_pseudopotential_is_reported(work, gaas, monkeypatch):
    monkeypatch.setattr(config, 'pseudo_dirs', list)
    with pytest.raises(ValueError, match=PSEUDO_ERROR):
        workflow.launch(request(gaas, 'scf', 'qe'), start=False)


def test_impossible_requests_are_refused(si):
    q = request(si, 'relax', 'gpaw', functional='TB09')  # a potential without an energy has no forces
    q['expert'] = False
    with pytest.raises(ValueError):
        workflow.prepare(q)


def test_recipes_fit_the_material(si, benzene):
    for r in workflow.RECIPES:
        at = benzene if 'molecule' in r.get('for', ()) else si
        plan = workflow.recipe(r['id'], {'structure': S.to_dict(at), 'quality': 'quick', 'gap': 1.1})
        assert plan and all(s['label'] and s['params'] for s in plan)
        assert any(not s['skip'] for s in plan), r['id']


def test_estimates_grow_with_the_system(si):
    def seconds(at, **p):
        q = request(at, 'scf', 'gpaw', **p)
        return workflow.estimate(workflow.prepare(q)[0])['seconds']

    small = seconds(si, kpts=[4, 4, 4])
    assert seconds(si, kpts=[8, 8, 8]) > small
    assert seconds(si.repeat(2), kpts=[4, 4, 4]) > 5 * small


def test_real_wave_functions_at_gamma(si):
    """One k-point allows real wave functions, except where a later step or spin-orbit coupling needs complex ones."""

    def text(goal, kpts, **p):
        q = request(si.repeat(2), goal, 'qe', kpts=kpts, **p)
        return ''.join(v for k, v in workflow.prepare(q)[1]['files'].items() if k.endswith('.in'))

    assert 'K_POINTS gamma' in text('scf', [1, 1, 1])
    assert 'K_POINTS gamma' in text('relax', [1, 1, 1])
    assert 'K_POINTS gamma' not in text('scf', [2, 1, 1])
    assert 'K_POINTS gamma' not in text('scf', [1, 1, 1], soc=True)
    assert 'K_POINTS gamma' not in text('bands', [1, 1, 1])


def test_no_step_gets_more_pools_than_it_has_k_points(si):
    """Displaced supercells use a coarser grid than the job, here a single k-point: with more pools, processes would idle."""
    from studio import runner

    steps = workflow.prepare(request(si, 'phonons', 'qe', kpts=[2, 2, 2], options={'supercell': [2, 2, 2]}))[
        1
    ]['steps']
    assert [s['pools'] for s in steps] == [1]
    assert '-nk' not in runner._command(steps[0], 4, 3, '.')
    counts = [
        s['pools']
        for s in workflow.prepare(request(si, 'converge', 'qe', kpts=[4, 4, 4]))[1]['steps']
        if s['name'].startswith('kpts')
    ]
    assert counts == sorted(counts) and counts[0] < counts[-1]
    for cores in range(1, 33):
        for nk in range(1, 40):
            n = runner.pools(cores, nk)
            assert 1 <= n <= nk and cores % n == 0
