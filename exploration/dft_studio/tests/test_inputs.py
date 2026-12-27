"""Every goal, in every program that offers it, must give input files that are at least well formed."""

import ast
import inspect
import json
import re

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, graphene, molecule
from ase.calculators.emt import EMT
from ase.io.espresso import read_espresso_in
from ase.phonons import Phonons

from studio import (
    adsorption,
    advisor,
    analysis,
    barrier,
    builders,
    config,
    dots,
    estimates,
    library,
    recipes,
    result_trust,
    ribbons,
    run_pages,
    runner,
    server_answers,
    support,
    tools,
    workflow,
)
from studio import methods as M
from studio import structures as S
from studio.engines import builtin_moves, qe_coupling, qe_goals, qe_output, upf
from studio.planewave.atoms import Engine
from studio.planewave.calculation import Calculation

PSEUDO_ERROR = 'No pseudopotential file'

# what Studio reads of a fully relativistic file; this project ships none for silicon
RELATIVISTIC = """<UPF version="2.0.1">
<PP_HEADER element="Si" pseudo_type="NC" relativistic="full" has_so="T" core_correction="T" functional="PBE" z_valence="4.0" number_of_wfc="3"/>
<PP_CHI.1 l="0" pseudo_energy="-0.8"></PP_CHI.1><PP_CHI.2 l="1" pseudo_energy="-0.3"></PP_CHI.2><PP_CHI.3 l="1" pseudo_energy="-0.3"></PP_CHI.3>
<PP_RELWFC.1 lchi="0" jchi="0.5"/><PP_RELWFC.2 lchi="1" jchi="1.5"/><PP_RELWFC.3 lchi="1" jchi="0.5"/>
</UPF>
"""


@pytest.fixture(autouse=True)
def relativistic(tmp_path, monkeypatch):
    folder = tmp_path / 'relativistic'
    folder.mkdir()
    (folder / 'Si_FR.upf').write_text(RELATIVISTIC)
    before = config.pseudo_dirs
    monkeypatch.setattr(config, 'pseudo_dirs', lambda: [*before(), str(folder)])


def request(at, goal, engine, **params):
    p = advisor.advise(at, goal, 'quick', 1.0)['params']
    # TB09, suggested for optics, is in GPAW only
    if not M.knows(M.get(M.ENGINES, engine), M.functional_of(p)):
        p['functional'] = 'PBE'
    p.update(engine=engine, **params)
    if engine != 'gpaw':
        p['ecut'] = 700
    q = {'goal': goal, 'structure': S.to_dict(at), 'params': p, 'cores': 1, 'expert': True}
    if goal == 'slab':
        s, extra, k = builders.surface(at, (1, 1, 1), 8, 10, True)
        q.update(structure=S.to_dict(s), extra=extra)
        p['kpts'] = k
    if goal == 'stm':
        s, extra, k = builders.surface(at, (1, 1, 1), 8, 12, 'auto', tip=True)
        q.update(structure=S.to_dict(s), extra=extra)
        p['kpts'] = k
    if goal == 'adsorb':
        s, extra, _ = adsorption.landing(at, {'guest': 'atom:H', 'hkl': (1, 1, 1), 'thickness': 6})
        q.update(structure=S.to_dict(s), extra=extra)
        p.update(kpts=[2, 2, 1], spin=engine != 'gpaw' or not params.get('functional'))
    if goal == 'interface':
        s, extra, k, _ = builders.junction(at, at, (0, 0, 1), (0, 0, 1), 'A', 'B', tA=6, tB=6)
        q.update(structure=S.to_dict(s), extra=extra)
        p['kpts'] = k
    if goal == 'defect':
        s, extra, k = builders.defect(at, 'substitute', {'index': 0, 'element': 'P'}, 8)[:3]
        q.update(structure=S.to_dict(s), extra=extra)
        p['kpts'] = k
    if goal == 'barrier':
        s, extra, k, _ = barrier.hop(at, {'kind': 'vacancy', 'index': 0})
        q.update(structure=S.to_dict(s), extra=extra)
        p['kpts'] = k
    if goal == 'dots':
        s, extra, p['kpts'] = dots.dot(at, width=9, film='square')
        q.update(structure=S.to_dict(s), extra=extra)
    if goal == 'ribbon':
        layer = graphene(vacuum=7)
        layer.pbc = True
        s, extra, k = ribbons.ribbon(layer, (1, 0, 0), 3)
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
            assert not list(_calls_that_fail(text)), name
            # GPAW refuses these when the processes share the k-points; overlaps.py runs as one process
            assert name != 'calc.py' or 'collect_projections' not in text
        elif engine == 'qe' and name.endswith('.in') and '&control' in text.lower():
            # every namelist that opens is closed
            assert len(re.findall(r'(?m)^\s*&\w+', text)) == len(re.findall(r'(?m)^\s*/\s*$', text)), name
    json.dumps(job)


LANGUAGES = [{}, {'spin': True}, {'functional': 'HSE06'}, {'options': {'learn': False}}]


@pytest.mark.parametrize('goal', builtin_moves.GOALS)
@pytest.mark.parametrize('params', LANGUAGES)
def test_scripts_of_the_engine_speak_its_language(si, goal, params):
    """They are made from those for GPAW by exchanging words. One that was missed would only show when a run gets there."""
    text = workflow.prepare(request(si, goal, 'builtin', **params))[1]['files']['calc.py']
    known = {*inspect.signature(Calculation).parameters, 'charge', 'symmetry'}
    for call in (n for n in ast.walk(ast.parse(text)) if isinstance(n, ast.Call)):
        whose, _, name = ast.unparse(call.func).rpartition('.')
        if name == 'attach':
            assert {k.arg for k in call.keywords if k.arg} <= known, ast.unparse(call)
        if whose == 'calc':
            assert name in dir(Engine), ast.unparse(call)
    assert not re.search('gpaw|poissonsolver|occupations=|nbands=|3 - nspin|3 - calc|KohnSham', text)


def test_every_exchanged_word_is_there(si, monkeypatch):
    """A recipe for GPAW that changes takes the words along that the engine needs exchanged."""
    real, seen = builtin_moves.translated, set()

    def translated(text, goal):
        words = {**builtin_moves.WORDS.get(goal, {}), **builtin_moves.WORDS['any']}
        seen.update(word for word in words if word in text)
        return real(text, goal)

    monkeypatch.setattr(builtin_moves, 'translated', translated)
    for goal in builtin_moves.GOALS:
        for params in LANGUAGES:
            workflow.prepare(request(si, goal, 'builtin', **params))
    assert seen == {word for words in builtin_moves.WORDS.values() for word in words}


def _calls_that_fail(text):
    """Calls in a script of its own functions with arguments that these do not take."""
    tree = ast.parse(text)
    own = [n for n in tree.body if isinstance(n, ast.FunctionDef)]
    own = {n.name: n.args for n in own if sum(x.name == n.name for x in own) == 1}
    for call in (n for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)):
        a = own.get(call.func.id)
        if a is None or any(isinstance(x, ast.Starred) for x in call.args):
            continue
        places, named = [x.arg for x in a.args], {k.arg for k in call.keywords}
        given = {*places[: len(call.args)], *named}
        needed = {*places[: len(places) - len(a.defaults)]}
        needed |= {x.arg for x, d in zip(a.kwonlyargs, a.kw_defaults) if d is None}
        known = {*places, *(x.arg for x in a.kwonlyargs)}
        if (
            (len(call.args) > len(places) and not a.vararg)
            or (None not in named and needed - given)
            or (not a.kwarg and named - known - {None})
            or named & {*places[: len(call.args)]}
        ):
            yield ast.unparse(call)


def _alone(tree):
    """The parts of a script that only the first process runs, with the functions of the script that they call."""
    functions = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
    todo = [
        x
        for n in ast.walk(tree)
        if isinstance(n, ast.If) and ast.unparse(n.test) == 'world.rank == 0'
        for x in n.body
    ]
    seen = set()
    while todo:
        part = todo.pop()
        yield part
        for n in ast.walk(part):
            if isinstance(n, ast.Name) and n.id in functions and n.id not in seen:
                seen.add(n.id)
                todo.append(functions[n.id])


@pytest.mark.parametrize('goal', next(e['goals'] for e in M.ENGINES if e['id'] == 'gpaw'))
def test_no_process_is_left_waiting(si, goal):
    """GPAW objects need all processes for almost every answer. One process that asks alone waits forever."""
    q = request(si, goal, 'gpaw')
    if goal == 'tddft':
        q['params']['options'] = {'kernels': ['RPA', 'BSE'], 'momenta': True}
    text = workflow.prepare(q)[1]['files']['calc.py']
    for part in _alone(ast.parse(text)):
        names = {n.id for n in ast.walk(part) if isinstance(n, ast.Name)}
        assert not names & {'calc', 'df', 'gw', 'bse', 'chi0'}, ast.unparse(part)[:300]


@pytest.mark.parametrize('goal', next(e['goals'] for e in M.ENGINES if e['id'] == 'gpaw'))
def test_the_last_program_has_its_say(si, goal):
    """Either the GPAW script closes results.json itself, or Studio gathers the results once more when the programs after it have ended."""
    job, build = workflow.prepare(request(si, goal, 'gpaw'))[:2]
    closes = 'save(finished=True' in build['files']['calc.py']
    assert closes == (len(build['steps']) == 1)
    assert closes or not runner.writes_all(job)


def test_cutoff_follows_the_elements(si):
    """Oxygen and nitrogen need 450 eV even for a quick look (the gap of ZnO halves at 350 eV), and more where the place of an atom decides."""
    ecut = lambda at, goal: advisor.advise(at, goal, 'quick')['params']['ecut']  # noqa: E731
    zno = bulk('ZnO', 'wurtzite', a=3.25, c=5.2)
    ammonia = molecule('NH3', vacuum=4, pbc=True)
    assert ecut(si, 'scf') == 350 and ecut(si, 'barrier') == 350
    assert ecut(zno, 'scf') == ecut(zno, 'transport') == ecut(zno, 'defect') == 450
    assert ecut(ammonia, 'relax') >= 550 and ecut(ammonia, 'barrier') >= 600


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


@pytest.mark.parametrize('goal', ['bands', 'dos', 'optics', 'tddft', 'plasmon', 'transport', 'migdal'])
def test_the_potential_of_tb09_is_carried_over_before_it_is_used(si, goal):
    """GPAW reads neither the bands nor the file of a TB09 ground state correctly in its older code. It has to be handed to the newer code first."""
    lines = workflow.prepare(request(si, goal, 'gpaw', functional='TB09'))[1]['files']['calc.py'].splitlines()
    # What the script does itself, without the functions it defines
    steps = [x for x in lines if not x.startswith((' ', 'def ', '#'))]
    handed = next(i for i, x in enumerate(steps) if x.startswith('calc = carried(calc)'))
    uses = [
        i for i, x in enumerate(steps) if any(k in x for k in ('.fixed_density(', 'calc.dft', "'gs.gpw'"))
    ]
    assert uses and min(uses) > handed


def test_tb09_has_its_own_mixing(si):
    """GPAW's own fails for silicon; with two spins it is the better one (speed/README.md)."""

    def extra(**p):
        text = workflow.prepare(request(si, 'scf', 'gpaw', **p))[1]['files']['calc.py']
        return ast.literal_eval(re.search(r'^EXTRA = (.*)$', text, re.M)[1])

    assert extra(functional='TB09')['mixer']['beta'] == 0.25
    assert 'mixer' not in extra(functional='TB09', spin=True) and 'mixer' not in extra(functional='PBE')


def test_smaller_steps_reach_the_program(si, monkeypatch):
    """The remedy for a cycle that does not settle: a smaller share of the new density, and more steps allowed. It says that it takes longer."""
    monkeypatch.setattr(workflow, 'build', lambda job, build=workflow.build: {**build(job), 'missing': []})

    def number(engine, pattern, **p):
        text = '\n'.join(workflow.prepare(request(si, 'scf', engine, **p))[1]['files'].values())
        return [float(x) for x in re.findall(pattern, text)]

    for engine, share, steps in (
        ('gpaw', r"'beta': ([\d.]+)", r"'maxiter': (\d+)"),
        ('qe', r'mixing_beta\s*=\s*([\d.]+)', r'electron_maxstep\s*=\s*(\d+)'),
        ('abinit', r'diemix ([\d.]+)', r'nstep (\d+)'),
    ):
        # QE's from Studio, the others the program's own
        usual = {'gpaw': 0.05, 'qe': 0.7, 'abinit': 0.7}[engine]
        assert all(x < 0.5 * usual for x in number(engine, share, careful=True))
        assert len(number(engine, share, careful=True)) == 1
        assert number(engine, steps, careful=True)[0] > max([100, *number(engine, steps)])
        seconds = [
            estimates.estimate(request(si, 'scf', engine, careful=c), 1)['seconds'] for c in (False, True)
        ]
        assert seconds[1] > seconds[0]
    beta = [number('gpaw', r"'beta': ([\d.]+)", functional='TB09', careful=c)[0] for c in (True, False)]
    assert beta == [0.1, 0.25]


def test_recipes_fit_the_material(si, benzene):
    for r in recipes.RECIPES:
        at = benzene if 'molecule' in r.get('for', ()) else si
        plan = recipes.recipe(r['id'], {'structure': S.to_dict(at), 'quality': 'quick', 'gap': 1.1})
        assert plan and all(s['label'] and s['params'] and s['seconds'] > 0 for s in plan)
        assert any(not s['skip'] for s in plan), r['id']


def test_estimates_grow_with_the_system(si):
    def seconds(at, **p):
        q = request(at, 'scf', 'gpaw', **p)
        return estimates.estimate(workflow.prepare(q)[0])['seconds']

    small = seconds(si, kpts=[4, 4, 4])
    assert seconds(si, kpts=[8, 8, 8]) > small
    assert seconds(si.repeat(2), kpts=[4, 4, 4]) > 5 * small


def test_real_wave_functions_at_gamma(si):
    """One k-point allows real wave functions, except where a later step or spin-orbit coupling needs complex ones."""

    def text(goal, kpts, **p):
        q = request(si.repeat(2), goal, 'qe', kpts=kpts, **p)
        out = ''.join(v for k, v in workflow.prepare(q)[1]['files'].items() if k.endswith('.in'))
        assert out.count('K_POINTS') > 0
        return out

    assert 'K_POINTS gamma' in text('scf', [1, 1, 1])
    assert 'K_POINTS gamma' in text('relax', [1, 1, 1])
    assert 'K_POINTS gamma' not in text('scf', [2, 1, 1])
    x = text('scf', [1, 1, 1], soc=True)
    assert 'K_POINTS gamma' not in x and 'lspinorb = .true.' in x and re.search(r' Si\w*_FR\.upf\n', x)
    assert 'K_POINTS gamma' not in text('bands', [1, 1, 1])


def test_elastic_constants_get_a_cutoff_for_stresses(si):
    from ase.build import bulk

    mgo = bulk('MgO', 'rocksalt', a=4.25)
    assert advisor.advise(mgo, 'elastic', 'quick', 7.7)['params']['ecut'] == advisor.STIFF
    assert advisor.advise(si, 'elastic', 'quick', 1.1)['params']['ecut'] < 500


def test_each_program_gets_the_cutoff_of_its_pseudopotentials(si):
    a = advisor.advise(si, 'dfpt', 'standard', 1.1)
    assert a['params']['engine'] == 'qe' and a['params']['ecut'] == a['cutoffs']['qe'] == 1088
    assert a['cutoffs']['gpaw'] == advisor.advise(si, 'scf', 'standard', 1.1)['params']['ecut'] == 500


def test_hard_atoms_raise_the_cutoff():
    """Copper is within 0.1 eV of its converged energy at 76 Ry and within 0.01 eV at 84 Ry; its stress needs more."""
    ry = {
        (q, s): advisor.cutoff_nc(['Cu', 'Si'], q, s)[0] / advisor.RYDBERG
        for q in ('quick', 'standard')
        for s in (0, 1)
    }
    assert 76 <= ry['quick', 0] < 77 and 84 <= ry['standard', 0] < 85
    assert ry['quick', 1] == ry['standard', 1] and 92 < ry['quick', 1] < 96
    assert advisor.cutoff_nc(['Si'], 'quick') == (680, None) and advisor.cutoff_nc(['Cu', 'Si'])[1] == 'Cu'


@pytest.mark.parametrize('name, soft', [('{}_dojo_SR.upf', True), ('{}_ONCV_PBE-1.0.upf', False)])
def test_soft_atoms_lower_the_cutoff(monkeypatch, name, soft):
    """Silicon is within 0.01 eV of its converged energy at 20 Ry, sulphur at 36 and lead at 48. This was measured for the files of PseudoDojo, so
    others get the usual cutoff."""
    monkeypatch.setattr(
        upf,
        'choose_pseudos',
        lambda els, soc, chosen=None: ({e: {'path': '/files/' + name.format(e)} for e in els}, []),
    )

    def suggested(at, goal, quality='standard'):
        a = advisor.advise(at, goal, quality, 1.0)
        assert a['cutoffs']['qe'] == a['cutoffs']['builtin'] == a['cutoffs']['abinit']
        assert any(x['key'] == 'ecut_nc' for x in a['reasons']) == (
            a['cutoffs']['qe'] != advisor.QUALITY[quality]['nc']
        )
        return a['cutoffs']['qe']

    si, pbs, mgo = bulk('Si'), bulk('PbS', 'rocksalt', a=5.94), bulk('MgO', 'rocksalt', a=4.21)
    assert [suggested(si, 'bands', q) for q in advisor.QUALITY] == (
        [410, 550, 690] if soft else [680, 1088, 1224]
    )
    assert suggested(pbs, 'bands') == (920 if soft else 1088) and suggested(pbs, 'elastic') == (
        1030 if soft else 1088
    )
    assert suggested(si, 'optics') == suggested(mgo, 'bands') == 1088
    # SCAN is harder to integrate than PBE, r2SCAN is not
    advice, p = advisor.advise(si, 'bands', gap=1.0), {'engine': 'builtin', 'functional': 'SCAN'}
    assert (
        advisor.suited(advice, p)['ecut']
        == advisor.suited(advice, {**p, 'functional': 'libxc', 'xc': []})['ecut']
        == 1088
    )
    assert advisor.suited(advice, {**p, 'functional': 'r2SCAN'})['ecut'] == advice['cutoffs']['builtin']
    p = {**advisor.advise(si, 'bands', 'quick', 1.0)['params'], 'engine': 'builtin', 'ecut': 380}
    low = [x['text'] for x in advisor.validate(si, p, 'bands') if 'too low' in x['text']]
    assert not low if soft else 'Si needs 680 eV' in low[0]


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


def test_relaxation_of_the_scripts(tmp_path):
    """The optimiser that is written into GPAW scripts reaches the target and says how far it is."""
    import numpy as np
    from ase.build import bulk
    from ase.calculators.emt import EMT

    from studio.engines.downhill import Downhill
    from studio.engines.gpaw_pieces import DOWNHILL

    labels = []
    scope = {'np': np, 'progress': lambda *a: labels.append(a), 'Downhill': Downhill}
    exec(DOWNHILL, scope)
    at = bulk('Cu', cubic=True) * (2, 2, 2)
    del at[0]
    at.rattle(0.05, seed=3)
    at.calc = EMT()
    log = tmp_path / 'relax.log'
    assert scope['downhill'](at, 0.02, 60, str(log), at=(1, 2, 'Slab'))
    assert np.linalg.norm(at.get_forces(), axis=1).max() < 0.02
    assert len(log.read_text().splitlines()) == len(labels) + 1 < 12  # a line of headings
    assert labels[-1][:2] == (1, 2) and 'largest force' in labels[-1][2]


def test_screw_axes_are_used_only_where_gpaw_can(quartz, si):
    """GPAW's hybrid and response codes ignore the shift of such a symmetry: HSE06 would be wrong by eV (speed/shifted_symmetry.py)."""

    def used(at, goal, **p):
        return 'symmorphic' in workflow.prepare(request(at, goal, 'gpaw', **p))[1]['files']['calc.py']

    quartz = S.primitive(quartz)
    assert used(quartz, 'relax') and used(quartz, 'bands', functional='r2SCAN')
    assert not used(quartz, 'scf', functional='HSE06')
    assert not used(quartz, 'optics') and not used(quartz, 'tddft') and not used(quartz, 'phonons')
    moved = quartz.copy()
    # The shifts are no longer simple fractions: GPAW would need a huge grid
    moved.positions += (0.1, 0.23, 0.31)
    assert not used(moved, 'relax')
    assert not used(quartz * (2, 1, 1), 'relax')


@pytest.mark.parametrize(
    'mid',
    ['cur-Si-diamond', 'cur-GaAs-zincblende', 'cur-MoS2-2H', 'cur-NiAl-cscl', 'cur-Sn-diamond', 'cur-Cu-fcc'],
)
def test_standard_settings_pass_studios_own_checks(mid):
    """Nobody should follow the suggestion and then read that the grid or the cutoff was too coarse."""
    rec = library.get(mid)
    at = S.from_dict(rec)
    for g in M.GOALS:
        if g['id'] in ('surface', 'slab', 'interface', 'defect'):
            continue
        p = advisor.advise(at, g['id'], 'standard', rec.get('gap_exp'))['params']
        job = {'goal': g['id'], 'engine': p['engine'], 'params': p, 'structure': S.to_dict(at)}
        result = {'gap': {'metal': rec.get('gap_exp') == 0, 'gap': rec.get('gap_exp')}}
        checks = {t['title']: t for t in result_trust.trust(job, result, {'status': 'done'}, {})}
        for title in ('k-point spacing', 'Plane-wave cutoff'):
            if g['id'] != 'converge':
                assert checks[title]['level'] == 'ok', (g['id'], checks[title])


@pytest.mark.parametrize('mid', ['cur-Si-diamond', 'cur-MoS2-2H', 'cur-Cu-fcc'])
def test_the_grid_for_exact_exchange_passes_too(mid):
    """It is coarser than the usual one, except for a metal. Half of it is too coarse all the same."""
    at, gap = S.from_dict(library.get(mid)), library.get(mid).get('gap_exp')
    advice = advisor.advise(at, 'bands', 'standard', gap)
    grid = (advice['own_grids']['exact'] or advice['params'])['kpts']

    def level(k, functional):
        p = {**advice['params'], 'engine': 'builtin', 'functional': functional, 'kpts': k}
        job = {'goal': 'bands', 'engine': 'builtin', 'params': p, 'structure': S.to_dict(at)}
        checks = result_trust.trust(job, {'gap': {'metal': gap == 0, 'gap': gap}}, {'status': 'done'}, {})
        return next(t['level'] for t in checks if t['title'] == 'k-point spacing')

    assert level(grid, 'HSE06') == 'ok'
    assert level([max(1, n // 2) for n in grid], 'HSE06') == 'warn'
    assert level(grid, 'PBE') == ('ok' if gap == 0 else 'warn')


def test_parts_from_libxc(si):
    p = advisor.advise(si, 'scf', 'quick', 1.1)['params']
    q = {
        'goal': 'scf',
        'structure': S.to_dict(si),
        'params': {**p, 'functional': 'libxc', 'xc': []},
        'cores': 1,
    }
    d = server_answers.preview(q)
    assert [x['level'] for x in d['problems']] == ['error'] and 'one exchange' in d['problems'][0]['text']
    assert server_answers.preview({**q, 'params': {**q['params'], 'soc': True}})['problems'] == d['problems']
    q['params']['xc'] = ['GGA_C_LYP', 'GGA_X_B88']
    d = server_answers.preview(q)
    assert not d['problems'] and "XC = 'GGA_X_B88+GGA_C_LYP'" in d['files']['calc.py']
    assert run_pages.settings(q['params']).startswith('GGA_C_LYP + GGA_X_B88')
    # A potential without an energy: libxc would end the program
    q['params']['xc'] = ['GGA_X_LB', 'GGA_C_PBE']
    assert 'no energy' in server_answers.preview(q)['problems'][0]['text']


@pytest.mark.parametrize('engine', ['gpaw', 'qe', 'builtin'])
def test_meta_ggas_with_pseudopotentials_come_with_a_warning(si, engine):
    p = {**advisor.advise(si, 'scf', 'quick', 1.1)['params'], 'engine': engine}
    for functional in ('PBE', 'TPSS'):
        said = [x['text'] for x in advisor.validate(si, {**p, 'functional': functional}, 'scf')]
        assert any('made with PBE' in x for x in said) == (functional == 'TPSS' and engine != 'gpaw')


def test_one_question_for_many_materials(si, benzene, work, monkeypatch):
    """One method for all, a grid for each; what makes no sense is left out; with relaxations, each run waits for its own."""
    from studio import recipes, workflow

    mine = {'name': 'my silicon', 'structure': S.to_dict(si), 'gap': 1.17}
    others = [
        {'id': 'cur-Al-fcc'},
        {'id': 'cur-NiO-rocksalt'},
        {'name': 'benzene', 'structure': S.to_dict(benzene)},
    ]
    q = {
        'goal': 'bands',
        'materials': [mine, *others],
        'fixed': {'functional': 'PBE+U', 'engine': 'gpaw', 'kpts': [1, 1, 1], 'ecut': 432},
    }
    plan = {s['name']: s for s in recipes.screen(q)}
    assert 'molecule' in plan['benzene']['skip']
    assert {(s['params']['functional'], s['params']['ecut']) for s in plan.values()} == {('PBE+U', 432)}
    grids = [plan[n]['params']['kpts'] for n in ('my silicon', 'Al')]
    assert grids[0] != grids[1] and [1, 1, 1] not in grids
    assert set(plan['NiO']['params']['U']) == {'Ni'}

    q['fixed'] = {'functional': 'PBE', 'engine': 'gpaw'}
    q['materials'] = [mine, others[0], others[2]]
    alone = sum(s['seconds'] for s in recipes.screen(q))
    q['relax'] = True
    assert sum(s['seconds'] for s in recipes.screen(q)) > alone
    sent = []
    monkeypatch.setattr(workflow.runner, 'create', lambda job, build: sent.append(job) or f'run{len(sent)}')
    group, ids = recipes.launch_screen(q)
    assert [r['step_label'] for r in sent] == ['my silicon, relaxation', 'my silicon', 'Al, relaxation', 'Al']
    assert [r.get('after') for r in sent] == [None, 'run1', None, 'run3'] and len(ids) == 4
    assert {r['group'] for r in sent} == {group} and sent[0]['group_name'] == 'Band structure of 2 materials'


def test_magnetic_elements_are_magnetic_as_references(si):
    """Iron without its moments is 0.58 eV per atom too high, and so would be the energy to put it into a crystal."""
    from studio import builders, workflow

    at, extra, k = builders.defect(si, 'substitute', {'index': 0, 'element': 'Fe', 'n': [1, 1, 1]})
    text = {}
    for spin in (True, False):
        q = {'goal': 'defect', 'structure': S.to_dict(at), 'extra': extra, 'expert': True}
        q['params'] = {**advisor.advise(at, 'defect', 'quick', 1.1)['params'], 'spin': spin, 'kpts': k}
        text[spin] = workflow.prepare(q)[1]['files']['calc.py']
    assert text[True].count('ref.set_initial_magnetic_moments([2.5])') == 1  # iron, not silicon
    assert text[False].count('ref = Atoms') == 2 and 'ref.set_initial' not in text[False]


def test_moments_may_stretch_a_crystal():
    """In BaFe2As2 the moments of iron form stripes: parallel along one edge of the square, opposite along the other. With them the square
    becomes a rectangle. The rule that keeps the symmetry of a relaxation must allow that, and must still hold the square without moments."""
    from ase.constraints import FixSymmetry

    from studio.engines import gpaw_pieces

    space = {'np': np, 'FixSymmetry': FixSymmetry, 'Calculator': object, 'all_changes': None}
    exec(gpaw_pieces.CELL[: gpaw_pieces.CELL.index('# ---- the stress')], space)  # noqa: S102  (the functions of the script)
    at = Atoms('Fe4', cell=[5.6, 5.6, 6.5], pbc=True)
    at.set_scaled_positions([[0, 0, 0], [0.5, 0, 0], [0, 0.5, 0], [0.5, 0.5, 0]])
    pull = np.diag([1.0, -1.0, 0.0])  # a stress that makes one edge longer and the other one shorter
    for moments, free in ((None, 0.0), ([2, 2, -2, -2], 1.0)):
        a = at.copy()
        a.positions += 1e-5 * np.arange(12).reshape(4, 3)  # rounding errors
        a.set_initial_magnetic_moments(moments)
        space['keep_symmetry'](a)
        assert set(a.symbols) == {'Fe'} and np.allclose(a.positions - a.positions[0], at.positions, atol=1e-9)
        stress = np.array([pull[0, 0], pull[1, 1], 0, 0, 0, 0])
        a.constraints[0].adjust_stress(a, stress)
        assert np.allclose(stress[:3], free * np.diag(pull), atol=1e-9)


def test_a_recipe_runs_whole_or_not_at_all(si, monkeypatch):
    """Its last step needs pseudopotentials. Without them the first steps must not start either."""
    from studio import recipes, workflow

    sent = []
    monkeypatch.setattr(workflow.runner, 'create', lambda job, build: sent.append(job) or f'run{len(sent)}')
    q = {'name': 'silicon', 'structure': S.to_dict(si), 'quality': 'quick', 'gap': 1.1}
    build = workflow.build
    monkeypatch.setattr(workflow, 'build', lambda job: {**build(job), 'missing': []})
    _, ids = recipes.launch_recipe('target_full', q)
    assert [(j['goal'], j.get('after')) for j in sent] == [
        ('relax', None),
        ('scf', 'run1'),
        ('tddft', 'run1'),
        ('dfpt', 'run1'),
    ]
    assert len(ids) == 4 and all(j['inherit'] for j in sent[1:])
    sent.clear()
    monkeypatch.setattr(
        workflow, 'build', lambda job: {**build(job), 'missing': ['Si'] if job['goal'] == 'dfpt' else []}
    )
    with pytest.raises(ValueError, match='No pseudopotential file for Si'):
        recipes.launch_recipe('target_full', q)
    assert not sent


@pytest.mark.parametrize('goal', M.SPIN_ORBIT['qe'])
def test_spin_orbit_coupling_reaches_every_step(goal):
    """Quantum ESPRESSO: spinors in each pw.x input, and files made with the relativistic equation."""
    at = bulk('Sn', 'diamond', a=6.489)
    params = {'kpts': [4, 4, 4], 'options': {'qgrid': [2, 2, 2]}} if goal in ('tc', 'dfpt') else {}
    for soc in (False, True):
        _, build = workflow.prepare(request(at, goal, 'qe', soc=soc, **params))
        texts = [t for t in build['files'].values() if '&control' in t.lower()]
        assert texts
        assert all(('lspinorb' in t.lower()) == soc and ('noncolin' in t.lower()) == soc for t in texts)


@pytest.mark.parametrize(
    'functional, off', [('PBE', False), ('TPSS', True), ('M06-L', True), ('vdW-DF2', False)]
)
def test_symmetry_is_off_for_functionals_of_the_kinetic_energy(si, functional, off):
    """pw.x 7.6 returns wrong energies for them when it uses the symmetry of the crystal (docs/audit.md)."""
    for goal in ('scf', 'dos', 'eos'):
        q = request(si, goal, 'qe', functional=functional, kpts=[4, 4, 4])
        _, build = workflow.prepare(q)
        texts = [t for t in build['files'].values() if '&control' in t.lower()]
        assert texts and all(('nosym = .true.' in t) == off for t in texts)
    assert estimates.momenta(si, q['params']) == (32 if off else 8)  # for the estimate of the time


def test_functionals_of_the_kinetic_energy():
    found = {f['id'] for f in M.FUNCTIONALS if M.kinetic({'functional': f['id']})}
    assert found == {
        'r2SCAN',
        'SCAN',
        'TPSS',
        'revTPSS',
        'M06-L',
        'mBEEF',
        'TB09',
        'SCAN+rVV10',
        'r2SCAN+rVV10',
    }


@pytest.mark.parametrize(
    'functional, engine, said',
    [
        ('vdW-DF2', 'qe', 'GPAW and the built-in engine can'),
        ('rVV10', 'qe', 'The built-in engine can'),
        ('BEEF-vdW', 'qe', 'cannot combine'),
        ('PBE+D3', 'qe', None),
        ('rVV10', 'builtin', None),
        ('vdW-DF2', 'gpaw', None),
    ],
)
def test_attraction_of_distant_electrons_with_spin_orbit_coupling(si, functional, engine, said):
    """pw.x 7.6 stops with 'vdW-DF not available for noncollinear spin case'."""
    q = {
        **advisor.advise(si, 'scf', 'quick')['params'],
        'engine': engine,
        'functional': functional,
        'soc': True,
    }
    errors = [x['text'] for x in advisor.validate(si, q, 'scf') if 'spin-orbit coupling with' in x['text']]
    assert len(errors) == (said is not None) and all(said in x for x in errors)
    assert not any(
        'spin-orbit coupling with' in x['text'] for x in advisor.validate(si, {**q, 'soc': False}, 'scf')
    )


@pytest.mark.parametrize('engine', ['qe', 'builtin'])
def test_hubbard_u_on_a_shell_of_the_file(tmp_path, monkeypatch, engine):
    """Both programs take the orbitals from the pseudopotential. One without the shell is refused before the run."""
    zno = bulk('ZnO', 'wurtzite', a=3.25, c=5.2)
    for e, shells in (('Zn', ('3S', '3P', '3d', '4S')), ('O', ('2S', '2P'))):
        states = ''.join(
            f'<PP_CHI.{i} l="0" label="{x}" occupation="1.0"></PP_CHI.{i}>' for i, x in enumerate(shells, 1)
        )
        (tmp_path / f'{e}.upf').write_text(
            f'<UPF version="2.0.1">\n<PP_HEADER element="{e}" pseudo_type="NC" relativistic="scalar" has_so="F" z_valence="6.0"/>\n{states}\n</UPF>'
        )
    monkeypatch.setattr(config, 'pseudo_dirs', lambda: [str(tmp_path)])

    def text(**params):
        q = request(zno, 'scf', engine, functional='PBE+U', **params)
        return next(
            x for n, x in workflow.prepare(q)[1]['files'].items() if n.endswith(('.in', '.py')) and 'Zn' in x
        )

    wanted = {'qe': 'HUBBARD (ortho-atomic)\n  U Zn-3d 6.5\n', 'builtin': "hubbard={'Zn': ('3d', 6.5)}"}
    assert wanted[engine] in text(U={'Zn': 6.5})
    assert 'hubbard' not in text(U={'Zn': 0}).lower()
    file = tmp_path / 'Zn.upf'
    file.write_text(file.read_text().replace('3d', '4D'))
    with pytest.raises(ValueError, match=r'Zn.upf has no 3d orbital of Zn'):
        text(U={'Zn': 6.5})


def test_functionals_for_the_distance_of_layers():
    """Those with an attraction between distant electrons are suited to it, all others are not."""
    at = S.primitive(S.from_dict(library.get('cur-BN-hbn')))
    advice = advisor.advise(at, 'relax', 'standard')['functionals']
    for f in M.functionals():
        fit = advice[f['id']]['fit']
        if fit != 'no' and (f.get('disp') or M.distant(f)):
            assert fit in ('best', 'good'), f['id']
    assert {advice[x]['fit'] for x in ('PBE+rVV10L', 'r2SCAN+rVV10', 'optPBE-vdW')} == {'good'}
    assert advice['PBE']['fit'] == 'avoid'


@pytest.mark.parametrize('goal', ['scf', 'relax', 'dfpt'])
def test_d3_is_a_sum_over_pairs_everywhere(si, goal):
    """pw.x adds triples of atoms unless told otherwise, 14 meV per atom in silicon; GPAW and VASP do not."""
    for name, version in (('PBE+D3', 4), ('PBE+D3zero', 3)):
        _, build = workflow.prepare(request(si, goal, 'qe', functional=name, kpts=[4, 4, 4]))
        text = next(t for t in build['files'].values() if "'dft-d3'" in t.lower())
        assert f'dftd3_version = {version}' in text and 'dftd3_threebody = .false.' in text


def test_coupling_needs_grids_that_fit_together(si):
    al = bulk('Al', 'fcc', a=4.05)
    p = advisor.advise(al, 'tc', 'standard')['params']
    k, fine, q = qe_coupling.plan(p)
    assert all(a % b == 0 for a, b in zip(fine, q)) and k[0] == 2 * q[0]
    assert not [x for x in advisor.validate(al, p, 'tc') if x['level'] == 'error']
    p['kpts'], p['options'] = [5, 5, 5], {'qgrid': [4, 4, 4], 'fermi_factor': 2}
    assert [x for x in advisor.validate(al, p, 'tc') if 'momentum' in x['text']]
    p['spin'] = True
    assert [x for x in advisor.validate(al, p, 'tc') if 'non-magnetic' in x['text']]
    # The sound waves have no energy there: matdyn.x writes NaN
    p['spin'], p['options'] = (False, {'qgrid': [1, 1, 1], 'fermi_factor': 2})
    assert [x for x in advisor.validate(al, p, 'tc') if 'not defined' in x['text']]
    with pytest.raises(ValueError, match='more than one momentum'):
        workflow.prepare(request(al, 'tc', 'qe', options=p['options']))


def test_exact_exchange_is_sampled_everywhere(si):
    """With one momentum, as before, HSE06 gave silicon a gap of 2.8 eV: the exchange needs all the k-points."""
    grid = lambda text: [int(n) for n in re.findall(r'nqx\d = (\d+)', text)]  # noqa: E731
    text = workflow.prepare(request(si, 'scf', 'qe', functional='HSE06', kpts=[4, 4, 4]))[1]['files'][
        'scf.in'
    ]
    assert grid(text) == [4, 4, 4] and 'x_gamma_extrapolation = .false.' in text
    files = workflow.prepare(
        request(
            si,
            'converge',
            'qe',
            functional='PBE0',
            options={'ecuts': [400], 'kgrids': [[2, 2, 2], [3, 3, 3]]},
        )
    )[1]['files']
    several = [
        (grid(t), [int(n) for n in re.search(r'automatic\n\s*(\d+) (\d+) (\d+)', t).groups()])
        for t in files.values()
    ]
    assert len(several) == 3 and all(q == k for q, k in several)  # each run its own grid
    p = request(si, 'scf', 'qe', functional='HSE06', kpts=[4, 4, 4])['params']
    said = lambda nq: ' '.join(x['text'] for x in advisor.validate(si, {**p, 'options': {'nq': nq}}, 'scf'))  # noqa: E731
    assert 'fewer momenta' in said([2, 2, 2]) and 'divides' in said([3, 3, 3]) and 'momenta' not in said(None)


def test_too_few_momenta_of_the_exchange_are_noticed(si, tmp_path):
    """Also in runs that an older version prepared: the grid is read from what pw.x printed, not from what was asked for."""
    job, _ = workflow.prepare(request(si, 'elastic', 'qe', functional='HSE06', kpts=[4, 4, 4]))
    (tmp_path / 'strain0p.out').write_text('     EXX: q-point mesh:     1    1    1\n')
    results = {'exchange_grid': qe_output.exchange_grid(str(tmp_path)), 'gap': {'gap': 2.8, 'metal': False}}
    assert results['exchange_grid'] == [1, 1, 1]

    def check(r):
        checks = result_trust.trust(job, r, {'status': 'done'}, {})
        return next(t for t in checks if t['title'] == 'Exact exchange')

    found = check(results)
    assert found['level'] == 'warn' and 'too large' in found['text']
    again = {**job['params'], **found['fix']['params']}
    text = workflow.prepare(
        request(si, 'elastic', 'qe', **{k: v for k, v in again.items() if k != 'engine'})
    )[1]['files']
    assert all('nqx1 = 4' in t for n, t in text.items() if n.endswith('.in'))
    assert check({**results, 'exchange_grid': [4, 4, 4]})['level'] == 'ok'
    (tmp_path / 'strain0p.out').write_text('no exact exchange here')
    assert qe_output.exchange_grid(str(tmp_path)) is None


def test_dispersion_and_one_atom():
    """d3hess.x of Quantum ESPRESSO 7.6 crashes when the cell holds one atom: say so before the run, not after."""
    with pytest.raises(ValueError, match='single atom'):
        workflow.prepare(request(bulk('Al', 'fcc', a=4.05), 'tc', 'qe', functional='PBE+D3'))
    workflow.prepare(request(bulk('Al', 'fcc', a=4.05), 'tc', 'qe', functional='PBE+D2'))


def test_goals_that_need_a_gap_refuse_metals():
    for goal in ('gw', 'topology'):
        p = advisor.advise(bulk('Al', 'fcc', a=4.05), goal, 'quick')['params']
        found = advisor.validate(bulk('Al', 'fcc', a=4.05), p, goal)
        assert [x for x in found if x['level'] == 'error' and 'needs a gap' in x['text']]


def test_grid_tells_how_dense_the_points_are():
    si = bulk('Si', a=5.431)
    grid = advisor.advise(si, 'scf', 'standard', 1.1)['grid']
    length = 2 * np.pi * np.sqrt(3) / 5.431  # of the reciprocal vectors of an fcc cell, 1/A
    assert grid['lengths'] == pytest.approx([length] * 3, rel=1e-3)
    assert not grid['even'] and advisor.advise(si, 'optics', 'standard', 1.1)['grid']['even']


@pytest.mark.parametrize('engine', ['gpaw', 'qe'])
@pytest.mark.parametrize('goal', ['slab', 'interface'])
@pytest.mark.parametrize('grid', [[4, 4, 1], [8, 8, 1]])
def test_the_crystal_behind_a_surface_has_k_points_of_its_own(si, engine, goal, grid):
    """Its band edges are compared with those of the slab: the same points along the surface, and as many across it as its height needs. One point
    across it, as for the slab, would be wrong. A denser grid of the run makes this one denser too."""
    q = request(si, goal, engine)
    q['params']['kpts'] = grid
    job, build = workflow.prepare(q)
    x = job['extra']
    refs = {'slab': ['bulk_reference'], 'interface': ['refA', 'refB']}[goal]
    names = {'slab': ['bulk'], 'interface': ['bulk_a', 'bulk_b']}[goal]
    step = max(advisor.reciprocal_lengths(job['structure']['cell'])[:2]) / grid[0]
    for ref, name in zip(refs, names):
        height = advisor.reciprocal_lengths(x[ref]['cell'])[2]
        if engine == 'gpaw':
            text = re.search(rf'bulk_reference\({name}, \(([\d, ]+)\)', build['files']['calc.py'])[1]
            found = [int(v) for v in text.split(',')]
        else:
            found = [
                int(v)
                for v in re.search(r'K_POINTS automatic\s+(\d+ \d+ \d+)', build['files'][name + '.in'])[
                    1
                ].split()
            ]
        assert found[:2] == grid[:2] and found[2] > 1
        assert height / found[2] <= step * 1.01 and height / (found[2] - 1) > 0.8 * step


AWKWARD = 'It\'s a """test"""\n of \\N{x} {a} %s \\'


@pytest.mark.parametrize(('engine', 'goal'), [c for c in CASES if c[0] != 'vasp'])
def test_any_name_will_do(si, engine, goal):
    """Names that a person types stand in scripts and input files. Quotes, backslashes, braces and line breaks must do no harm there."""
    q = request(si, goal, engine)
    q['name'] = AWKWARD
    for k in ('nameA', 'nameB'):
        if k in (q.get('extra') or {}):
            q['extra'][k] = AWKWARD
    job, build = workflow.prepare(q)
    assert job['name'] == AWKWARD  # the pages show what was typed
    seen = False
    for name, text in build['files'].items():
        if name.endswith('.py'):
            compile(text, name, 'exec')
        lines = [line for line in text.splitlines() if '”””test”””' in line]
        seen = seen or bool(lines)
        assert '"""test' not in text and all('It’s a' in line and '%s /' in line for line in lines)
    assert seen
    assert not [line for line in runner.shell(dict(job, steps=[])).splitlines() if line.startswith(' of ')]


def test_displaced_supercells_keep_the_moments():
    """Vibrations of a magnet: every atom of the larger cell starts with the moment that it has in the small one."""
    import phonopy
    from phonopy.structure.atoms import PhonopyAtoms

    at = bulk('NiO', 'rocksalt', a=4.17, cubic=True)
    up = np.where(at.get_scaled_positions()[:, 2] < 0.1, 2.0, -2.0)  # planes across z in turn
    at.set_initial_magnetic_moments(np.where(at.symbols == 'Ni', up, 0))
    q = request(at, 'phonons', 'gpaw')
    assert q['params']['spin']
    q['params']['options'] = {'supercell': [2, 1, 1]}
    text = workflow.prepare(q)[1]['files']['calc.py']
    part = text[text.index('SUPERCELL =') : text.index('size = tuple')]
    space = {'atoms': at, 'np': np, 'phonopy': phonopy, 'PhonopyAtoms': PhonopyAtoms}
    exec(part, space)
    for cell in space['cells']:
        assert len(cell) == 16 and sum(cell.magnetic_moments) == 0
        for symbol, x, m in zip(cell.symbols, cell.scaled_positions, cell.magnetic_moments):
            assert m == (0 if symbol == 'O' else 2 if abs(x[2] - round(x[2])) < 0.1 else -2)
    assert 'magmoms=sc.magnetic_moments' in text


@pytest.mark.parametrize('goal', ['scf', 'bands', 'relax', 'dos', 'converge', 'eos', 'phonons'])
def test_a_strong_magnet_has_bands_for_all_its_electrons(goal):
    """One spin direction holds half of the electrons and half of the moment. With fewer bands the moment is capped and nothing tells."""
    at = bulk('Fe', cubic=True).repeat((2, 2, 1))
    for engine in ('qe', 'abinit'):
        if (engine, goal) not in CASES:
            continue
        build = workflow.prepare(request(at, goal, engine))[1]
        electrons = build['meta']['nel']  # none without pseudopotentials
        moment = at.get_initial_magnetic_moments().sum()  # 2.3 for each atom
        for name, text in build['files'].items():
            found = re.findall(r'\bnbnd = (\d+)|\bnband (\d+)', text)
            if '&SYSTEM' in text or engine == 'abinit':
                assert found, name
            cells = float((re.findall(r'\bnat = (\d+)', text) or [len(at)])[0]) / len(at)
            for n in found:
                assert int(n[0] or n[1]) >= cells * (electrons + moment) / 2 + 4, name


def test_vasp_bands_for_every_kind_of_functional(si):
    """VASP cannot take the density as fixed when the functional needs more than the density."""
    for name, fixed in (
        ('PBE', True),
        ('PBEsol', True),
        ('HSE06', False),
        ('r2SCAN', False),
        ('TB09', False),
    ):
        files = workflow.prepare(request(si, 'bands', 'vasp', functional=name))[1]['files']
        assert ('KPOINTS_path' in files) == fixed and ('KPOINTS_OPT' in files) != fixed
        assert ('set ICHARG = 11, rename' in files['README.txt']) == fixed


def test_vasp_moments_with_spin_orbit_coupling(si):
    """With spin-orbit coupling VASP wants three numbers for each atom, and takes 1 1 1 for every atom that has none."""

    def incar(s, **p):
        files = workflow.prepare(request(s, 'scf', 'vasp', soc=True, **p))[1]['files']
        return dict(x.split(' = ', 1) for x in files['INCAR'].splitlines())

    x = incar(si)
    assert x['LSORBIT'] == '.TRUE.' and x['MAGMOM'] == f'{3 * len(si)}*0'
    iron = S.primitive(S.from_dict(library.get('cur-Fe-bcc')))
    x = incar(iron, spin=True)
    m = [float(v) for v in x['MAGMOM'].split()]
    assert len(m) == 3 * len(iron) and m[:2] == [0, 0] and m[2] > 1


@pytest.mark.parametrize('mid', ['cur-TiCoSb-halfheusler', 'cur-NiTe2-1T', 'cur-MnTe-nias', 'cur-Fe-bcc'])
def test_suggested_settings_are_never_refused_over_magnetism(mid):
    """Goals without magnetic moments, and spin-orbit coupling, do not go together with them: the suggestion has to choose."""
    rec = library.get(mid)
    at = S.from_dict(rec)
    for g in M.GOALS:
        p = advisor.advise(at, g['id'], 'standard', rec.get('gap_exp'))['params']
        assert not (p['spin'] and p['soc'])
        problems = advisor.validate(at, p, g['id'])
        errors = [x['text'] for x in problems if x['level'] == 'error']
        assert not [t for t in errors if 'magnet' in t and 'without magnetism' not in t or 'Spin' in t], (
            g['id'],
            errors,
        )
        if g['id'] in M.SPINLESS:  # but the page says what was left out
            assert any('can carry a magnetic moment' in x['text'] for x in problems), g['id']


def test_a_crystal_known_to_be_magnetic_stays_magnetic():
    at = S.from_dict(library.get('cur-NiO-rocksalt'))
    at = at.repeat((1, 1, 2)) if len(at) == 2 else at
    m = [2.0 * (-1) ** i if s == 'Ni' else 0 for i, s in enumerate(at.get_chemical_symbols())]
    at.set_initial_magnetic_moments(m)
    p = advisor.advise(at, 'wannier')['params']
    assert p['spin'] and any(
        'magnetic' in x['text'] and x['level'] == 'error' for x in advisor.validate(at, p, 'wannier')
    )


def test_elements_that_gpaw_does_not_have():
    """Technetium and the actinides: another program is suggested, or the page says at once that it cannot be done."""
    tc = bulk('Tc', 'hcp', a=2.74, c=4.40)
    for g in M.GOALS:
        a = advisor.advise(tc, g['id'], 'standard', 0.0)
        p = a['params']
        refused = [x['text'] for x in advisor.validate(tc, p, g['id']) if 'no dataset for Tc' in x['text']]
        assert bool(refused) == (p['engine'] == 'gpaw'), g['id']
        if p['engine'] != 'gpaw':
            assert not support.refusal(M.functional(p['functional']), p['engine'], g['id'], p)
        else:
            assert not M.answers(M.get(M.ENGINES, 'qe'), g['id']), g['id']
    reasons = advisor.advise(bulk('Th', 'fcc', a=5.08), 'scf')['reasons']
    assert any('PseudoDojo set has none for Th' in x['text'] for x in reasons)


def test_a_missing_pseudopotential_is_named_for_wannier_functions(monkeypatch):
    monkeypatch.setattr(upf, 'pseudos', list)
    at = bulk('Si')
    p = dict(advisor.advise(at, 'wannier', 'quick', 1.1)['params'], engine='qe')
    _, b = workflow.prepare({'goal': 'wannier', 'structure': S.to_dict(at), 'params': p, 'expert': True})
    assert b['missing'] == ['Si']


def test_vibrations_of_elements_without_a_standard_weight():
    """phonopy has no mass for polonium, astatine, radium ... and refused to make the displaced cells."""
    at = bulk('Po', 'sc', a=3.35)
    p = dict(advisor.advise(at, 'phonons', 'quick', 0.0)['params'], engine='qe', functional='PBE')
    _, b = workflow.prepare({'goal': 'phonons', 'structure': S.to_dict(at), 'params': p})
    assert b['meta']['ndisp'] == 1
    assert S.for_phonopy(S.to_dict(at)).masses == pytest.approx([208.98], abs=0.01)


INNER_GOALS = [g for e, g in CASES if e == 'gpaw' and g != 'ribbon']


@pytest.mark.parametrize('goal', INNER_GOALS)
def test_gallium_keeps_its_outermost_inner_shell(goal):
    """The datasets that come with GPAW freeze Ga 3d. Every script makes the better one before it starts, and the second script of a job finds it."""
    at = bulk('GaN', 'wurtzite', a=3.19, c=5.19)
    job, build = workflow.prepare(request(at, goal, 'gpaw'))
    text = build['files']['calc.py']
    assert text.count('\ninner_shells()') == 1 and "INNER = {'Ga': 13}" in text
    assert text.index('\ninner_shells()') < text.index('GPAW(')
    assert re.search(r"'setups': \{[^}]*'Ga': '13'", text)
    if 'overlaps.py' in build['files']:
        assert "abspath('datasets')" in build['files']['overlaps.py']


def test_only_these_elements_get_other_datasets(si):
    at = bulk('GaN', 'wurtzite', a=3.19, c=5.19)
    text = lambda at, **p: workflow.prepare(request(at, 'scf', 'gpaw', **p))[1]['files']['calc.py']  # noqa: E731
    assert 'inner_shells' not in text(at, functional='GLLB-SC')
    assert 'inner_shells' not in text(si)


def test_the_spin_of_the_orbitals_is_written(si):
    """Curvature and spin: pw2wannier90 writes the Pauli matrices between the Bloch states, and a last step turns them to the orbitals."""
    b = workflow.prepare(request(si, 'berry', 'qe'))[1]
    names = [x['name'] for x in b['steps']]
    # spins belong to the orbitals as symmetry.py left them; the last step gives exact bands to compare with
    assert names[-4:] == ['wannier', 'symmetry', 'spin', 'bands']
    text = b['files']['prepare.py']
    assert (
        re.search(r'^ORBITALS, SPINORS = \w+, True', text, re.M)
        and 'write_spn' in text
        and 'write_tb' in text
    )
    plain = workflow.prepare(request(si, 'berry', 'qe', soc=False))[1]
    assert 'spin' not in [x['name'] for x in plain['steps']]
    assert re.search(r'^ORBITALS, SPINORS = \w+, False', plain['files']['prepare.py'], re.M)


# ---------------------------------------------------------------- grids of momenta
def primitive(i):
    return S.primitive(S.from_dict(library.get(i)))


@pytest.mark.parametrize(
    ('name', 'group'),
    [
        ('cur-Si-diamond', [0, 1, 2]),
        ('cur-GaN-wurtzite', [0, 1]),
        ('cur-TiO2-rutile', [0, 1]),
        ('cur-Sn-betaSn', [0, 1, 2]),
        ('cur-BaFe2As2-thcr2si2', [0, 1, 2]),
    ],
)
def test_a_grid_has_the_symmetry_of_its_crystal(name, group):
    """Asked of spglib, which knows nothing of the functions tested here: the momenta that differ, on a grid that keeps every rotation."""
    import spglib

    at = primitive(name)
    assert advisor.tied(at) == group
    k = advisor.kgrid(at, 0.25)
    b = advisor.reciprocal_lengths(at.cell[:])
    assert all(x / n <= 0.25 + 1e-6 for x, n in zip(b, k, strict=True))
    R = advisor.turns(at)
    assert advisor.keeping(k, R).all()
    _, points = spglib.get_ir_reciprocal_mesh(k, (at.cell[:], at.get_scaled_positions(), at.numbers))
    found = {tuple(np.round(p / np.array(k), 6) % 1) for p in points}
    assert len(found) == np.prod(k)
    which, _ = spglib.get_ir_reciprocal_mesh(k, (at.cell[:], at.get_scaled_positions(), at.numbers))
    assert advisor.different(k, R) == len(set(which))


def test_body_centred_crystals_need_fewer_momenta_on_a_denser_grid():
    at = primitive('cur-Sn-betaSn')
    loose, whole = advisor.kgrid(at.cell[:], 0.25), advisor.kgrid(at, 0.25)
    R = advisor.turns(at)
    assert not advisor.keeping(loose, R).all() and np.prod(whole) > np.prod(loose)
    assert advisor.different(whole, R) < 0.6 * advisor.different(loose, R)


def test_no_momenta_across_empty_space():
    layer = tools.monolayer(S.from_dict(library.get('cur-MoS2-2H')))
    grid = advisor.advise(layer, 'scf')['grid']
    assert len(grid['flat']) == 1 and grid['tied'] == [0, 1] and grid['flat'][0] == 2
    assert advisor.kgrid(layer, 0.2, grid['flat'])[2] == 1


def flat_layer():
    at = graphene('BN', a=2.51, vacuum=7.5)
    at.pbc = True
    return at


def test_the_empty_space_above_a_layer_keeps_its_height(si):
    """No force holds it, so every program must be told, and only for a layer."""

    def text(at, engine, **more):
        files = workflow.prepare(request(at, 'relax', engine, relax_cell=True, **more))[1]['files']
        return '\n'.join(v for k, v in files.items() if not k.endswith('.py') or k == 'calc.py')

    layer = flat_layer()
    for engine, line in (
        ('qe', "cell_dofree = '2Dxy'"),
        ('abinit', 'optcell 9'),
        ('vasp', 'LATTICE_CONSTRAINTS = .TRUE. .TRUE. .FALSE.'),
        ('gpaw', 'KeepEmpty(atoms.cell[[0, 1]])'),
    ):
        assert line in text(layer, engine), engine
        assert line.split()[0] not in text(si, engine) or engine == 'abinit', engine
    assert 'optcell 2' in text(si, 'abinit')
    # forces that symmetry makes zero say nothing about the electrons: ABINIT must watch the potential instead
    assert 'tolvrs ' in text(si, 'abinit') and 'toldff' not in text(si, 'abinit')
    # ABINIT compares stress times strfact with the limit of the forces: 0.05 GPa
    said = {
        x.split()[0]: float(x.split()[1])
        for x in text(si, 'abinit').split('\n')
        if x.startswith(('tolmxf', 'strfact'))
    }
    assert said['tolmxf'] / said['strfact'] * 29421 == pytest.approx(0.05, rel=0.01)
    # a layer that stands upright: only GPAW can hold it
    upright = layer.copy()
    upright.rotate(90, 'x', rotate_cell=True)
    p = advisor.advise(upright, 'relax', 'quick', 4.5)['params'] | {'relax_cell': True}
    assert not [x for x in advisor.validate(upright, p, 'relax') if x['level'] == 'error']
    bad = advisor.validate(upright, p | {'engine': 'qe', 'ecut': 900}, 'relax')
    assert any('lies flat' in x['text'] for x in bad if x['level'] == 'error')


@pytest.mark.parametrize('turn', [0, 35])
def test_a_relaxed_layer_ignores_a_pull_across_it(turn):
    """The constraint of the GPAW script, on a layer of copper atoms in any orientation: a false stress across the layer moves nothing, and the
    layer finds the same size as from its energies alone."""
    from ase.build import fcc111
    from ase.calculators.emt import EMT
    from ase.constraints import FixConstraint
    from ase.filters import FrechetCellFilter
    from ase.optimize import BFGS
    from ase.stress import full_3x3_to_voigt_6_stress, voigt_6_to_full_3x3_stress

    from studio.engines import gpaw_goals

    way = np.array([0.3, 1, 0.2])

    class Pulled(EMT):
        """EMT with a false stress across the layer, as empty space with a finite cutoff gives."""

        def calculate(self, atoms=None, properties=('energy',), system_changes=()):
            super().calculate(atoms, ['energy', 'stress'], system_changes)
            n = np.cross(atoms.cell[0], atoms.cell[1])
            n /= np.linalg.norm(n)
            side = atoms.cell[0] / np.linalg.norm(atoms.cell[0])
            false = 0.02 * np.outer(n, n) + 0.01 * (np.outer(n, side) + np.outer(side, n))
            self.results['stress'] = self.results['stress'] + full_3x3_to_voigt_6_stress(false)

    def layer(a):
        at = fcc111('Cu', (1, 1, 1), a=a * 2**0.5, vacuum=6)
        at.pbc = True
        at.rotate(turn, way, rotate_cell=True)
        return at

    sizes = np.linspace(2.35, 2.55, 41)
    energies = []
    for a in sizes:
        at = layer(a)
        at.calc = EMT()
        energies.append(at.get_potential_energy())
    i = int(np.argmin(energies))
    fit = np.polyfit(sizes[i - 2 : i + 3], energies[i - 2 : i + 3], 2)
    best = -fit[1] / 2 / fit[0]

    atoms = layer(1.02 * best)
    before = atoms.cell[:].copy()
    atoms.calc = Pulled()
    names = {
        'np': np,
        'FixConstraint': FixConstraint,
        'full_3x3_to_voigt_6_stress': full_3x3_to_voigt_6_stress,
        'voigt_6_to_full_3x3_stress': voigt_6_to_full_3x3_stress,
        'atoms': atoms,
    }
    exec(gpaw_goals.EMPTY.replace('REPEATS', '[0, 1]'), names)  # noqa: S102
    BFGS(FrechetCellFilter(atoms), logfile=None).run(fmax=1e-4, steps=100)
    assert np.allclose(atoms.cell[2], before[2], atol=1e-9)
    assert np.linalg.norm(atoms.cell[0]) == pytest.approx(best, abs=1e-3)
    assert atoms.cell.angles()[2] == pytest.approx(before_angle(before), abs=1e-3)


def before_angle(cell):
    a, b = cell[0], cell[1]
    return np.degrees(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b)))


def test_elastic_constants_of_a_layer_are_those_of_its_plane():
    layer = flat_layer()
    text = workflow.prepare(request(layer, 'elastic', 'gpaw'))[1]['files']['calc.py']
    assert re.findall(r'(?m)^PATTERNS = (\[.*?\])', text) == ['[0, 1, 5]']
    upright = layer.copy()
    upright.rotate(90, 'x', rotate_cell=True)
    p = advisor.advise(upright, 'elastic', 'quick', 4.5)['params']
    assert any(
        'lie flat' in x['text'] for x in advisor.validate(upright, p, 'elastic') if x['level'] == 'error'
    )
    chain = layer.repeat((1, 1, 1))
    chain.cell[1] = [0, 20, 0]
    p = advisor.advise(chain, 'eos', 'quick', 4.5)['params']
    for goal in ('eos', 'elastic'):
        assert any(
            'empty space' in x['text'] for x in advisor.validate(chain, p, goal) if x['level'] == 'error'
        )


def test_vibrations_are_read_from_quantum_espresso(tmp_path, monkeypatch):
    """From the displaced cells and the forces of pw.x to the energies of the vibrations. A fast model of aluminium takes the place of pw.x."""
    pytest.importorskip('matplotlib')  # ASE, with which the result is compared, loads it for its vibrations
    at = bulk('Al', a=4.0)
    q = request(at, 'phonons', 'qe', kpts=[2, 2, 2], options={'supercell': [3, 3, 3]})
    job, build = workflow.prepare(q)
    job['meta'] = build['meta']
    for name, text in build['files'].items():
        if name.endswith('.in'):
            (tmp_path / name).write_text(text)
    inputs = sorted(tmp_path.glob('disp*.in'))
    assert len(inputs) == job['meta']['ndisp'] == 1
    forces = {}
    for i, p in enumerate(inputs):
        with open(p) as f:
            x = read_espresso_in(f)
        x.calc = EMT()
        level = {'e': np.zeros((1, 1, 1)), 'kfrac': np.zeros((1, 3)), 'f': np.ones((1, 1, 1)), 'fermi': 0.0}
        forces[f'd{i}'] = {'forces': x.get_forces(), 'noncolin': False, 'lsda': False, 'nel': 3, **level}
        p.with_suffix('.out').write_text('JOB DONE')
    monkeypatch.setattr(qe_goals, 'stored', lambda folder, prefix, turn=None: forces.get(prefix))
    r = runner.collected(str(tmp_path), job)
    assert r['phonons_ready'] and r['supercell'] == [3, 3, 3]

    top = analysis.phonons(str(tmp_path))['max_meV']
    # the same from ASE: the fastest wave at X, by moving the atoms of a long cell along it
    ph = Phonons(at, EMT(), supercell=(3, 3, 3), delta=0.02, name=str(tmp_path / 'ase'))
    ph.run()
    ph.read(acoustic=True)
    path = at.cell.bandpath('GXWKGL', npoints=140)
    assert top == pytest.approx(1000 * ph.band_structure(path.kpts).max(), rel=0.02)


@pytest.mark.parametrize('goal', ['phonons', 'heat', 'conduct'])
def test_one_atom_has_no_vibrations(goal):
    """Its whole crystal moves with it. Two atoms in the cell, or a larger supercell, are enough."""
    text = 'A supercell of one atom'
    for at, n, refused in ((bulk('Al'), 1, True), (bulk('Al'), 2, False), (bulk('Si'), 1, False)):
        p = {**advisor.advise(at, goal, 'quick')['params'], 'options': {'supercell': [n, n, n]}}
        assert any(x['text'].startswith(text) for x in advisor.validate(at, p, goal)) == refused


def test_electrons_that_a_program_computes():
    """All programs keep the 3d shell of gallium. That of arsenic is in the files of Quantum ESPRESSO and of the built-in engine, not in those of GPAW."""
    gaas = bulk('GaAs', 'zincblende', 5.65)
    assert [estimates.electrons(gaas, e) for e in ('gpaw', 'qe', 'builtin')] == [18, 28, 28]
    si = bulk('Si')
    assert {estimates.electrons(si, e) for e in ('gpaw', 'qe', 'builtin')} == {8}


@pytest.mark.parametrize('goal', ['scf', 'elastic', 'phonons', 'heat'])
def test_programs_smooth_metals_about_equally(goal):
    """The Fermi function smooths more than cold smearing of the same number, so the programs get different numbers. Where a gap has to stay, they are equal."""
    al, si = bulk('Al', 'fcc', a=4.05), bulk('Si', 'diamond', a=5.43)
    a = advisor.advise(al, goal, 'standard', 0.0)
    assert a['widths'] == {'gpaw': 0.1, 'vasp': 0.1, 'abinit': 0.1, 'qe': 0.27, 'builtin': 0.27}
    for engine, width in a['widths'].items():
        p = advisor.suited(a, {**a['params'], 'engine': engine})
        assert p['smearing'] == width
        assert advisor.suited(a, {**p, 'smearing': 0.05}, ('smearing',))['smearing'] == 0.05
    assert len(set(advisor.advise(si, goal, 'standard', 1.17)['widths'].values())) == 1
