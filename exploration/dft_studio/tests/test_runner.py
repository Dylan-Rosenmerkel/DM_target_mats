"""The life of a job, with a small Python script in place of a DFT program."""

import ast
import contextlib
import glob
import os
import re
import subprocess
import sys
import threading
import time

import pytest

from studio import config, runner, track
from studio import structures as S
from studio.files import read_json, write_json


def test_a_run_loads_all_it_needs_when_it_starts():
    """Studio may be updated during a run. Whatever is loaded only at the end would then be a new part next to old ones."""
    script = """
import ast, importlib.util, sys
from studio import runner, track
runner.load()
late = set()
for name, module in list(sys.modules.items()):
    if name.split('.')[0] != 'studio' or not getattr(module, '__file__', None):
        continue
    package = name if hasattr(module, '__path__') else name.rpartition('.')[0]
    with open(module.__file__) as f:
        tree = ast.parse(f.read())
    for part in (n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)):
        for n in ast.walk(part):
            if isinstance(n, ast.ImportFrom) and n.level:
                base = importlib.util.resolve_name('.' * n.level + (n.module or ''), package)
                for x in [base, *(f'{base}.{a.name}' for a in n.names)]:
                    try:
                        found = x not in sys.modules and importlib.util.find_spec(x) is not None
                    except ModuleNotFoundError:
                        found = False
                    if found:
                        late.add(f'{name}.{part.name}')
print(*sorted(late))
"""
    out = subprocess.run([sys.executable, '-c', script], capture_output=True, text=True, check=True)
    others = {  # preparing a run, or the work of the server
        'studio.adsorption.landing',
        'studio.engines.gpaw_excited.wannier',
        'studio.engines.gpaw_migdal.migdal',
        'studio.migdal.two_pairs',
        'studio.own._kinds',
        'studio.own.menus',
        'studio.own_calculations.prepare',
        'studio.runner.stop',
        'studio.runner._start',
    }
    assert set(out.stdout.split()) <= others


def test_the_map_of_the_code_is_complete():
    """docs/architecture.md names every module, and none that is gone."""
    root = os.path.dirname(config.EXAMPLES)
    with open(os.path.join(root, 'docs', 'architecture.md'), encoding='utf-8') as f:
        named = {n for n in re.findall(r'`(\w+)\.py`', f.read()) if not n.startswith('test_')}
    main, engines = (
        {n[:-3] for n in os.listdir(os.path.join(root, 'studio', *d)) if n.endswith('.py') and n[0] != '_'}
        for d in ((), ('engines',))
    )
    assert main <= named <= main | engines


def test_every_module_can_be_the_first():
    """Modules that import each other in a circle work or fail depending on which one a program asks for first."""
    script = """
import importlib, pkgutil, sys
import studio
names = [m.name for m in pkgutil.walk_packages(studio.__path__, 'studio.') if not m.name.endswith('__main__')]
names = [n for n in names if not n.startswith(('studio.hamiltonians', 'studio.calculations'))]  # examples of files of users
assert len(names) > 100
for name in names:
    for loaded in [x for x in sys.modules if x.split('.')[0] == 'studio']:
        del sys.modules[loaded]
    try:
        importlib.import_module(name)
    except ImportError as e:
        print(name, e)
"""
    out = subprocess.run([sys.executable, '-c', script], capture_output=True, text=True, check=True)
    assert out.stdout == ''


def meanings(tree):
    """Names that a module imports and that one of its functions, or a branch of it, uses for something else: {function: names}."""
    imported = {
        (a.asname or a.name).split('.')[0]
        for n in tree.body
        if isinstance(n, (ast.Import, ast.ImportFrom))
        for a in n.names
    }
    out = {}
    for part in (n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.Lambda))):
        names = [n for n in ast.walk(part) if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)]
        twice = {n.id for n in names} | {n.arg for n in ast.walk(part.args) if isinstance(n, ast.arg)}
        if twice & imported:
            out[getattr(part, 'name', 'lambda')] = twice & imported
    return out


def test_an_imported_name_has_one_meaning():
    """Once, `S = {}` in the branch for elastic constants hid the module `S` in the branch for vibrations, which then lost its results."""
    bad = 'import a as S\n\n\ndef f(x):\n    if x:\n        S = {}\n        return S\n    return S.b\n'
    assert meanings(ast.parse(bad)) == {'f': {'S'}}
    root = os.path.dirname(config.EXAMPLES)
    files = [p for x in ('studio', 'app') for p in glob.glob(f'{root}/{x}/**/*.py', recursive=True)]
    assert len(files) > 60
    found = {}
    for p in files:
        with open(p, encoding='utf-8') as f:
            found |= {f'{os.path.relpath(p, root)}: {k}': v for k, v in meanings(ast.parse(f.read())).items()}
    assert found == {}


def test_results_that_could_not_be_read_are_read_again(monkeypatch, tmp_path):
    """The reason is shown, the working files stay, and a second attempt gives the results."""
    d, job = str(tmp_path / 'run'), {'goal': 'scf', 'engine': 'qe', 'params': {'options': {}}, 'steps': []}
    os.makedirs(d + '/tmp')
    write_json(d + '/job.json', job)

    def broken(*_):
        raise KeyError('energy')

    s = {'status': 'done', 'started': 1.0, 'finished': 3.0}
    monkeypatch.setattr(runner, 'collected', broken)
    runner.finish(d, job, s)
    write_json(d + '/state.json', s)
    assert s['collect_error'] == "KeyError: 'energy'" and os.path.isdir(d + '/tmp')
    assert runner.read_again(d)['collect_error'] == "KeyError: 'energy'"

    monkeypatch.setattr(runner, 'collected', lambda *_: {'energy_eV': -1.0})
    assert 'collect_error' not in runner.read_again(d)
    assert read_json(d + '/state.json') == {'status': 'done', 'started': 1.0, 'finished': 3.0}
    assert read_json(d + '/results.json') == {'energy_eV': -1.0, 'finished': True, 'wall_s': 2.0}
    assert not os.path.exists(d + '/tmp')


def make(at, script, **job):
    build = {
        'files': {'calc.py': script},
        'steps': [
            {'name': 'Test', 'label': 'Test', 'cmd': ['@python', 'calc.py'], 'out': 'test.out', 'mpi': False}
        ],
    }
    j = {
        'name': 'test',
        'goal': 'scf',
        'engine': 'gpaw',
        'formula': 'Si',
        'cores': 1,
        'structure': S.to_dict(at),
        'params': {'functional': 'PBE', 'ecut': 300, 'kpts': [1, 1, 1]},
        **job,
    }
    return runner.create(j, build)


def wait(jid, wanted, seconds=30):
    t = time.time()
    while time.time() - t < seconds:
        runner.tick()
        s = runner.state(runner.folder(jid))
        if s['status'] in wanted:
            return s
        time.sleep(0.2)
    raise AssertionError(f'still {s["status"]}, wanted {wanted}')


def test_success(work, si):
    jid = make(si, "import json; json.dump({'energy': -1.0}, open('results.json', 'w'))")
    s = wait(jid, {'done', 'failed'})
    assert s['status'] == 'done', s
    assert read_json(os.path.join(runner.folder(jid), 'results.json'))['energy'] == -1.0


def test_failure_is_explained(work, si):
    jid = make(si, "raise MemoryError('out of memory')")
    s = wait(jid, {'done', 'failed'})
    assert s['status'] == 'failed'
    assert s['error']['title'] and s['error']['fix']


def test_an_earlier_attempt_does_not_speak_for_the_new_one(work, si):
    jid = make(si, "raise MemoryError('out of memory')")
    wait(jid, {'failed'})
    d = runner.folder(jid)
    write_json(os.path.join(d, 'results.json'), {'energy': 5.0})
    write_json(os.path.join(d, 'progress.json'), {'done': 3, 'total': 4, 'label': 'x', 'time': 0})
    with open(os.path.join(d, 'calc.py'), 'w') as f:
        f.write("import sys; sys.exit('No space left on device')")
    runner.launch(jid)
    s = wait(jid, {'done', 'failed'})
    assert s['error']['title'] == 'The disk is full', s
    assert not os.path.exists(os.path.join(d, 'progress.json'))
    assert not os.path.exists(os.path.join(d, 'results.json'))


def test_the_end_of_a_run_that_disappeared(work, si):
    """It ended when it last wrote something, not when its last step began."""
    jid = make(si, 'pass')
    d, now = runner.folder(jid), time.time()
    state = {
        'status': 'running',
        'pid': 2**22 + 7,
        'created': 1.0,
        'started': now - 9000,
        'step_started': now - 9000,
    }
    write_json(os.path.join(d, 'state.json'), state)
    for name in os.listdir(d):
        os.utime(os.path.join(d, name), (now - 9000,) * 2)
    with open(os.path.join(d, 'test.out'), 'w') as f:
        f.write('step 7')
    os.utime(os.path.join(d, 'test.out'), (now - 600,) * 2)
    write_json(os.path.join(d, 'notes.json'), {'star': True})  # a person looked at it later
    s = runner.state(d)
    assert s['status'] == 'failed' and s['finished'] == pytest.approx(now - 600, abs=1)


def test_no_half_a_run_is_left(work, si):
    job = {
        'name': 'x',
        'goal': 'scf',
        'engine': 'qe',
        'formula': 'Si',
        'structure': S.to_dict(si),
        'params': {},
    }
    for build in (
        {'files': {}, 'steps': [], 'meta': {'pseudos': {'Si': '/not/there.upf'}}},
        {'files': {'a/b': 'x'}, 'steps': []},
    ):
        with pytest.raises((ValueError, OSError)):
            runner.create(job, build)
    assert os.listdir(config.JOBS) == []


def test_a_run_starts_once(work, si):
    """The click of a person, the clock of the server and a second Studio may all want to start it at the same moment."""
    jid = make(si, "import time; open('ran', 'a').write('x'); time.sleep(1)")
    ready, started = threading.Barrier(8), []

    def start():
        ready.wait()
        with contextlib.suppress(ValueError):  # another one was faster
            started.append(runner.launch(jid))

    crowd = [threading.Thread(target=start) for _ in range(8)]
    for t in crowd:
        t.start()
    for t in crowd:
        t.join()
    assert len(started) == 1
    assert wait(jid, {'done', 'failed'})['status'] in ('done', 'failed')
    d = runner.folder(jid)
    with open(os.path.join(d, 'ran')) as f:
        assert f.read() == 'x'
    assert not os.path.exists(os.path.join(d, '.starting'))


def test_a_start_that_was_cut_off(work, si):
    """The computer went down in the middle of a start: the mark it left holds for a minute only."""
    jid = make(si, 'pass')
    mark = os.path.join(runner.folder(jid), '.starting')
    os.mkdir(mark)
    with pytest.raises(ValueError, match='being started'):
        runner.launch(jid)
    os.utime(mark, (time.time() - 100,) * 2)
    runner.launch(jid)
    wait(jid, {'done', 'failed'})


def test_a_broken_run_does_not_hold_up_the_others(work, si, capsys):
    bad = make(si, 'pass', after='../nowhere')
    good = make(si, 'pass')
    s = wait(good, {'done', 'failed'})
    assert s['status'] in ('done', 'failed') and runner.state(runner.folder(bad))['status'] == 'queued'
    assert 'bad job id' in capsys.readouterr().err


def test_stopped_before_it_began(work, si):
    """A person can be faster than the start of the process."""
    jid = make(si, "open('ran', 'w')")
    d = runner.folder(jid)
    write_json(os.path.join(d, 'state.json'), {'status': 'stopped', 'created': 1.0})
    assert runner.main(d) == 143
    assert not os.path.exists(os.path.join(d, 'ran')) and runner.state(d)['status'] == 'stopped'


def test_settings_that_cannot_be_read(work):
    """A slip in a file edited by hand must not take every page down, and what was in it is kept."""
    p = work / 'config.json'
    p.write_text('{"cores": 4, "clusters": [{"name": "Rack"},]}')
    assert config.load() == config.DEFAULTS and p.exists()
    assert config.store({'cores': 2})['cores'] == 2 and config.load()['cores'] == 2
    assert 'Rack' in (work / 'config.json.unreadable').read_text()
    p.write_text('[]')
    assert config.load() == config.DEFAULTS


def test_a_value_that_json_does_not_know(work):
    p = str(work / 'x.json')
    write_json(p, {'a': 1})
    with pytest.raises(TypeError):
        write_json(p, {'a': {1, 2}})
    assert read_json(p) == {'a': 1} and os.listdir(work) == ['x.json']


def test_stop(work, si):
    jid = make(si, 'import time; time.sleep(60)')
    wait(jid, {'running'})
    time.sleep(1)
    runner.stop(jid)
    assert wait(jid, {'stopped'})['status'] == 'stopped'


def test_one_after_the_other(work, si):
    a = make(si, "import time, json; time.sleep(2); json.dump({}, open('results.json', 'w'))")
    b = make(si, "import json; json.dump({}, open('results.json', 'w'))")
    wait(a, {'running'})
    assert runner.state(runner.folder(b))['status'] == 'queued'
    wait(b, {'done'})
    assert runner.state(runner.folder(a))['status'] == 'done'


@pytest.mark.parametrize('bad', ['../x', '', '.hidden', 'a/b', 'x' * 100])
def test_job_names_cannot_leave_the_folder(bad):
    with pytest.raises(ValueError):
        runner.folder(bad)


def test_jobs_created_together_stay_apart(work, si):
    ids = [make(si, 'pass') for _ in range(4)]
    assert len(set(ids)) == 4


def test_a_run_is_recognised_without_proc(monkeypatch, tmp_path):
    """A Mac has no /proc: the command line then comes from ps. A number that now belongs to another program is not the run."""
    import builtins
    import subprocess
    import sys

    real = builtins.open

    def none(path, *a, **k):
        if str(path).startswith('/proc'):
            raise FileNotFoundError(path)
        return real(path, *a, **k)

    monkeypatch.setattr(builtins, 'open', none)
    folder = str(tmp_path / '1224-101010-Si-scf')
    p = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(30)', folder])
    try:
        assert runner._alive({'pid': p.pid}, folder)
        assert not runner._alive({'pid': p.pid}, str(tmp_path / '1224-111111-Ge-scf'))
    finally:
        p.kill()
        p.wait()
    assert not runner._alive({'pid': p.pid}, folder)


def test_the_cores_of_a_mac(monkeypatch):
    """Only the fast ones count where there are two kinds: all processes of a run wait for the slowest."""
    from types import SimpleNamespace

    from studio import config

    known = {'hw.perflevel0.physicalcpu': '8\n', 'hw.physicalcpu': '10\n'}

    def run(cmd, **_):
        if cmd[0] != 'sysctl':
            raise FileNotFoundError(cmd[0])
        return SimpleNamespace(stdout=known.get(cmd[-1], ''))

    monkeypatch.setattr(config.subprocess, 'run', run)
    assert config.cores_found() == 8
    del known['hw.perflevel0.physicalcpu']  # Intel
    assert config.cores_found() == 10


@pytest.mark.parametrize(
    'said, title',
    [
        (
            'Error in routine setup (1):\n     too few spin up bands\n',
            'Not enough bands for all the electrons',
        ),
        (
            'Error in routine cdiaghg (1):\n     problems computing cholesky\n',
            'The band solver lost its footing',
        ),
        (
            'Error in routine divide_et_impera (1):\n     some nodes have no k-points\n',
            'More k-point groups than k-points',
        ),
        ('Error in routine davcio (10):\n     error writing file\n', 'Ground state failed'),
        ('mpirun noticed that process rank 0 exited on signal 6 (Aborted).\n', 'Ground state failed'),
    ],
)
def test_normal_output_is_not_taken_for_the_reason(tmp_path, said, title):
    """Every output of pw.x names its pools, and its table of times lists the solvers."""
    normal = '     K-points division:     npool     =       2\n     c_bands      :      0.05s\n     cdiaghg      :      0.01s\n'
    (tmp_path / 'scf.out').write_text(normal + said + normal)
    step = {'out': 'scf.out', 'label': 'Ground state'}
    assert track.explain(str(tmp_path), {}, step, 1)['title'] == title


def test_the_message_is_the_reason_not_what_followed_it(tmp_path):
    """MPI and ABINIT end with lines that only say that they stop."""
    step = {'out': 'stdout.txt', 'label': 'GPAW'}
    lines = [
        'Traceback (most recent call last):',
        '  File "calc.py", line 280, in charges',
        '    x = density()',
        '  File "/env/gpaw/core.py", line 172, in start',
        '    assert sphere.rank == rank',
        '           ^^^^^^^^^^^^^^^^^^^',
        'AssertionError',
    ]
    end = "GPAW CLEANUP (node 0): <class 'AssertionError'> occurred.  Calling MPI_Abort!\nprterun has exited due to rank 0\n"
    by_two = [f'rank={r} L{i:02d}: {x}' for r in (0, 1) for i, x in enumerate(lines)]
    for text in (lines, by_two):
        (tmp_path / 'stderr.txt').write_text('\n'.join(text) + '\n' + end + 'x' * 7000)
        raw = track.explain(str(tmp_path), {}, step, 1)['raw']
        assert (
            raw == 'AssertionError\nFile "/env/gpaw/core.py", line 172, in start\nassert sphere.rank == rank'
        )
    (tmp_path / 'stderr.txt').write_text('')
    (tmp_path / 'log').write_text(
        '--- !WARNING\nmessage: |\n    Never mind.\n...\n--- !DilatmxError\nsrc_line: 247\nmessage: |\n    Dilatmx has been exceeded.\n'
        '    Action: use a larger one.\n...\n\n abinit_abort: decision taken to exit. Check above messages for more info\n'
    )
    raw = track.explain(str(tmp_path), {}, {'out': 'log', 'label': 'ABINIT'}, 1)['raw']
    assert raw == 'Dilatmx has been exceeded.\nAction: use a larger one.'


def test_a_failed_run_offers_what_helps(tmp_path):
    """Only what this run has not tried yet, and what its program and question allow."""
    step = {'out': 'scf.out', 'label': 'Ground state'}

    def buttons(said, goal='scf', cores=4, **params):
        (tmp_path / 'scf.out').write_text(said)
        p = {'engine': 'qe', 'functional': 'PBE', 'smearing': 0.02, **params}
        job = {'engine': p['engine'], 'goal': goal, 'cores': cores, 'params': p}
        return track.explain(str(tmp_path), job, step, 1)['do']

    lost = '     convergence NOT achieved after 100 iterations: stopping\n'
    first = buttons(lost)
    assert [x['label'] for x in first] == [
        'Repeat with smaller steps',
        'Repeat with a smearing of 0.05 eV',
        'Look at the structure',
    ]
    assert [x.get('params') for x in first] == [{'careful': True}, {'smearing': 0.05}, None]
    assert [x['label'] for x in buttons(lost, careful=True, smearing=0.2)] == ['Look at the structure']
    assert [x['label'] for x in buttons(lost, engine='builtin', smearing=0.06)] == [
        'Repeat with a smearing of 0.1 eV',
        'Look at the structure',
    ]
    narrow = 'RuntimeError: convergence NOT achieved with a smearing of 0.01 eV, but with one of 0.1 eV\n'
    assert buttons(narrow, engine='builtin', smearing=0.01)[0] == {
        'label': 'Repeat with a smearing of 0.1 eV',
        'params': {'smearing': 0.1},
    }
    assert buttons('Cannot allocate memory\n')[0] == {'label': 'Repeat on 2 of 4 cores', 'cores': 2}
    assert buttons('Cannot allocate memory\n', cores=1) == []
    no_libxc = 'libxc needed for this functional\n'
    assert [x['label'] for x in buttons(no_libxc, functional='SCAN')] == ['Repeat with GPAW', 'Open Settings']
    # GPAW has no answer to this question
    assert [x['label'] for x in buttons(no_libxc, goal='tc', functional='SCAN')] == ['Open Settings']


@pytest.mark.parametrize(
    ('command', 'place', 'name'),
    [
        (['@abinit', 'run.abi'], 'abinit', 'ABINIT'),
        (['@qe/pw.x', '-in', 'scf.in'], 'qe_bin', 'Quantum ESPRESSO'),
        (['@python', 'model.py', '@wannier90'], 'wannier90', 'Wannier90'),
    ],
)
def test_a_program_that_is_not_there_is_named(monkeypatch, command, place, name):
    monkeypatch.setattr(config, place, lambda: '')
    with pytest.raises(ValueError, match=f'{name} was not found'):
        runner._command({'cmd': command}, 1, 1, '.')
