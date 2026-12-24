"""The life of a job, with a small Python script in place of a DFT program."""

import os
import subprocess
import sys
import time

import pytest

from studio import runner, track
from studio import structures as S
from studio.files import read_json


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
        'studio.runner.tick',
    }
    assert set(out.stdout.split()) <= others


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
