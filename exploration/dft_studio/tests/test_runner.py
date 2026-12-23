"""The life of a job, with a small Python script in place of a DFT program."""

import os
import time

import pytest

from studio import runner
from studio import structures as S
from studio.files import read_json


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
