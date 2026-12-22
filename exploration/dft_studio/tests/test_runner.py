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
