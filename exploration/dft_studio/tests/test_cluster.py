"""Runs on another computer. A shell script stands in for ssh: it runs the commands here, in a home folder of its own, with a small queue."""

import os
import stat
import subprocess
import tarfile
import time

import pytest

from studio import cluster, config, runner
from studio import structures as S
from studio.files import read_json, write_json

SSH = """#!/bin/bash
# ssh -o .. -o .. HOST COMMAND
[ -f "{home}/offline" ] && {{ echo "ssh: connect to host $5 port 22: No route to host" >&2; exit 255; }}
[ -f "{home}/locked" ] && {{ echo "me@host: Permission denied (publickey,password)." >&2; exit 255; }}
export HOME="{home}" PATH="{home}/bin:$PATH"
cd "$HOME"
echo "$6" >> asked.txt
exec bash -c "$6"
"""
# the queue: one file per job with its state and the process that works on it
SBATCH = """#!/bin/bash
echo "Welcome to the test cluster" >&2
n=$(( $(ls "$HOME/queue" | wc -l) + 101 ))
grep '^#SBATCH' "$2" > "$HOME/queue/$n.header"
cp "$2" "$HOME/spool-$n.sh"
( SLURM_SUBMIT_DIR="$PWD" setsid bash "$HOME/spool-$n.sh" > wrapper.log 2>&1 < /dev/null & echo $! > "$HOME/queue/$n" )
echo "$n;test"
"""
SQUEUE = """#!/bin/bash
[ -f "$HOME/busy" ] && { echo "slurm_load_jobs error: Unable to contact slurm controller" >&2; exit 1; }
for f in "$HOME"/queue/*; do
  case "$f" in *.header) continue;; esac
  [ -f "$HOME/hold" ] && { echo "$(basename "$f") PENDING"; continue; }
  kill -0 "$(cat "$f")" 2>/dev/null && echo "$(basename "$f") RUNNING"
done
exit 0
"""
SCANCEL = """#!/bin/bash
kill -TERM -- "-$(cat "$HOME/queue/$1")"
"""
GPAW = """#!/bin/bash
shift
exec python3 "$@"
"""
MPIRUN = """#!/bin/bash
echo "cores: $2"
shift 2
exec "$@"
"""


@pytest.fixture
def there(work, tmp_path, monkeypatch):
    """The home folder of the other computer."""
    home = tmp_path / 'there'
    for d in ('bin', 'queue'):
        (home / d).mkdir(parents=True)
    tools = {'sbatch': SBATCH, 'squeue': SQUEUE, 'scancel': SCANCEL, 'gpaw': GPAW, 'mpirun': MPIRUN}
    for name, text in {**{f'bin/{k}': v for k, v in tools.items()}, 'ssh': SSH.format(home=home)}.items():
        (home / name).write_text(text)
        (home / name).chmod(stat.S_IRWXU)
    monkeypatch.setenv('DFT_STUDIO_SSH', str(home / 'ssh'))
    # a login shell reads /etc/profile, which resets PATH
    (home / '.bash_profile').write_text(f'export PATH="{home}/bin:$PATH"\n')
    cluster.ASKED.clear()
    return home


def settle(**more):
    return cluster.save(
        [{'name': 'Test', 'host': 'me@host', 'folder': '~/studio', 'scheduler': 'slurm', 'cores': 3, **more}]
    )[0]


def make(at, script, **job):
    step = {'name': 'Test', 'label': 'Bands', 'cmd': ['@python', 'calc.py'], 'out': 'gpaw.txt', 'mpi': True}
    j = {
        'name': 'Si: a "test"; rm -rf $HOME',
        'goal': 'scf',
        'engine': 'gpaw',
        'formula': 'Si',
        'cores': 3,
        'cluster': 'Test',
        'structure': S.to_dict(at),
        'params': {'functional': 'PBE', 'ecut': 300, 'kpts': [1, 1, 1]},
        **job,
    }
    return runner.create(j, {'files': {'calc.py': script}, 'steps': [step]})


def wait(jid, wanted, seconds=30):
    end = time.time() + seconds
    while time.time() < end:
        runner.tick()
        cluster.follow(force=True)
        s = runner.state(runner.folder(jid))
        if s['status'] in wanted:
            return s
        time.sleep(0.2)
    raise AssertionError(f'still {s}, wanted {wanted}')


GOOD = """
import json, os, time
open('gpaw.txt', 'w').write('hello')
os.makedirs('tmp', exist_ok=True); open('tmp/wave', 'w').write('large')
json.dump({'done': 1, 'total': 4, 'label': 'Halfway'}, open('progress.json', 'w'))
while os.path.exists(os.path.expanduser('~/wait')): time.sleep(0.05)
json.dump({'energy': -1.0}, open('results.json', 'w'))
"""


@pytest.mark.parametrize('scheduler', ['slurm', 'none'])
def test_a_run_goes_there_and_comes_back(there, si, scheduler):
    settle(scheduler=scheduler, header='#SBATCH --account=abc', setup='export NOTE=1')
    (there / 'wait').touch()
    jid = make(si, GOOD)
    d = runner.folder(jid)
    s = wait(jid, {'running'})
    assert s['remote']['cluster'] == 'Test' and s['remote']['job'].isdigit()
    end = time.time() + 20
    while time.time() < end and not (read_json(os.path.join(d, 'progress.json')) and s.get('step')):
        time.sleep(0.2)
        cluster.follow(force=True)
        s = runner.state(d)
    assert read_json(os.path.join(d, 'progress.json'))['label'] == 'Halfway'
    assert s['step'] == 1 and s['step_name'] == 'Bands' and s['remote']['queue'] == 'running'
    (there / 'wait').unlink()
    s = wait(jid, {'done', 'failed'})
    assert s['status'] == 'done', (s, runner._tail(os.path.join(d, 'wrapper.log')))
    assert read_json(os.path.join(d, 'results.json'))['energy'] == -1.0
    assert 'cores: 3' in runner._tail(os.path.join(d, 'stdout.txt'))
    assert runner._tail(os.path.join(d, 'gpaw.txt')) == 'hello'
    far = there / 'studio' / jid
    assert (far / 'results.json').exists() and not (
        far / 'tmp'
    ).exists()  # working files are cleared on both sides
    if scheduler == 'slurm':
        header = (there / 'queue' / '101.header').read_text()
        assert '--ntasks=3' in header and '--account=abc' in header and '--time=24:00:00' in header


def test_the_clock_of_a_run(there, si):
    """A run that began and ended while Studio was closed lasted as long as it did, not until Studio was opened again."""
    settle()
    (there / 'wait').touch()
    jid = make(si, GOOD)
    runner.tick()
    cluster.follow(force=True)  # sent; from now on nobody asks
    far, start = there / 'studio' / jid, time.time()
    while not (far / 'progress.json').exists() and time.time() < start + 20:
        time.sleep(0.05)
    (there / 'wait').unlink()
    while not (far / '.finished').exists() and time.time() < start + 20:
        time.sleep(0.05)
    begin, end = (int(x) for x in (far / '.times').read_text().split())
    (far / '.times').write_text(f'{begin - 5000}\n{end - 1000}\n')
    s = wait(jid, {'done', 'failed'})
    assert s['status'] == 'done' and (s['started'], s['finished']) == (begin - 5000, end - 1000)
    r = read_json(os.path.join(runner.folder(jid), 'results.json'))
    assert r['energy'] == -1.0


@pytest.mark.parametrize(
    ('said', 'code', 'good'),
    [
        ('JOB DONE.', 0, True),
        ('JOB DONE.', 3, True),
        ('stopping', 0, False),
        ('convergence NOT achieved\nJOB DONE.', 0, False),
    ],
)
def test_quantum_espresso_is_judged_by_its_words(there, si, said, code, good):
    """It returns 3 when a relaxation used up its steps and 0 after some errors: run.sh must see it as Studio does here."""
    settle()
    (there / 'bin' / 'pw.x').write_text(f'#!/bin/bash\nprintf "{said}\\n"; exit {code}\n')
    (there / 'bin' / 'pw.x').chmod(stat.S_IRWXU)
    j = {
        'name': 'x',
        'goal': 'scf',
        'engine': 'qe',
        'formula': 'Si',
        'cores': 1,
        'cluster': 'Test',
        'structure': S.to_dict(si),
    }
    j['params'] = {'functional': 'PBE', 'ecut': 300, 'kpts': [1, 1, 1]}
    step = {
        'name': 'a',
        'label': 'a',
        'cmd': ['@qe/pw.x', '-in', 'a.in'],
        'out': 'a.out',
        'mpi': True,
        'kind': 'pw',
    }
    last = {'name': 'b', 'label': 'b', 'cmd': ['@studio', 'b.py'], 'out': 'b.out'}
    jid = runner.create(j, {'files': {'a.in': '', 'b.py': 'print("reached")'}, 'steps': [step, last]})
    s = wait(jid, {'done', 'failed'})
    d = runner.folder(jid)
    assert (s['status'] == 'done') is good, s
    assert ('reached' in runner._tail(os.path.join(d, 'b.out'))) is good
    assert runner.succeeded(step, code, os.path.join(d, 'a.out')) is good


def test_a_failure_is_explained(there, si):
    settle()
    s = wait(make(si, "raise MemoryError('out of memory')"), {'done', 'failed'})
    assert s['status'] == 'failed' and s['rc'] == 1
    assert 'MemoryError' in s['error']['raw'] and s['error']['fix']


def test_stop(there, si):
    settle()
    (there / 'wait').touch()
    jid = make(si, GOOD)
    s = wait(jid, {'running'})
    assert runner.stop(jid)['status'] == 'stopped'
    time.sleep(0.5)
    pid = int((there / 'queue' / s['remote']['job']).read_text())
    alive = subprocess.run(
        ['ps', '-o', 'stat=', '-g', str(pid)], capture_output=True, text=True
    ).stdout.split()
    assert all(x.startswith('Z') for x in alive), alive
    cluster.follow(force=True)
    assert runner.state(runner.folder(jid))['status'] == 'stopped'


def test_silence_is_not_the_end(there, si):
    """No connection, or a queue that does not answer: the run stays alive, and the page says what is wrong."""
    settle()
    (there / 'wait').touch()
    jid = make(si, GOOD)
    d = runner.folder(jid)
    wait(jid, {'running'})
    (there / 'offline').touch()
    cluster.follow(force=True)
    s = runner.state(d)
    assert s['status'] == 'running' and 'No route to host' in s['remote']['trouble']
    (there / 'offline').unlink()
    (there / 'busy').touch()
    cluster.follow(force=True)
    s = runner.state(d)
    assert s['status'] == 'running' and s['remote']['queue'] == 'unknown' and not s['remote']['trouble']
    (there / 'busy').unlink()
    (there / 'wait').unlink()
    assert wait(jid, {'done', 'failed'})['status'] == 'done'


def test_waiting_in_the_queue(there, si):
    settle()
    (there / 'hold').touch()
    (there / 'wait').touch()
    jid = make(si, GOOD)
    d = runner.folder(jid)
    for _ in range(3):
        runner.tick()
        cluster.follow(force=True)
    s = runner.state(d)
    assert s['status'] == 'queued' and s['remote']['queue'] == 'waiting' and 'started' not in s
    runner.stop(jid)


def test_a_run_that_vanishes(there, si, monkeypatch):
    """Killed by the cluster: no finish mark, no results."""
    monkeypatch.setattr(cluster, 'PATIENCE', 0.5)
    settle()
    (there / 'wait').touch()
    jid = make(si, GOOD)
    s = wait(jid, {'running'})
    subprocess.run(['pkill', '-KILL', '-s', (there / 'queue' / s['remote']['job']).read_text().strip()])
    s = wait(jid, {'done', 'failed'})
    assert s['status'] == 'failed' and 'ended this run early' in s['error']['title']


def test_login_that_asks_a_question(there, si):
    settle()
    (there / 'locked').touch()
    s = wait(make(si, GOOD), {'failed'})
    assert 'Could not be sent' in s['error']['title'] and 'password' in s['error']['text']


def test_connection_test(there):
    c = settle()
    found = cluster.test(c)
    assert found['programs']['sbatch'].endswith('/bin/sbatch') and not found['missing']
    assert (there / 'studio').is_dir()
    (there / 'bin' / 'gpaw').unlink()
    (there / 'bin' / 'sbatch').unlink()
    missing = cluster.test({**c, 'setup': 'echo noise; echo pw.x=/fake'})['missing']
    assert len(missing) == (2 if not found['programs'].get('pw.x') else 1)


@pytest.mark.parametrize(
    'bad',
    [
        {'host': '-oProxyCommand=touch /tmp/x'},
        {'host': 'a b'},
        {'host': 'a;b'},
        {'folder': '~/x; rm -rf ~'},
        {'folder': '~/../x'},
        {'folder': 'relative'},
        {'name': ''},
        {'name': '../x'},
        {'scheduler': 'other'},
        {'cores': 0},
        {'hours': -1},
    ],
)
def test_entries_are_checked(work, bad):
    with pytest.raises(ValueError):
        settle(**bad)
    assert config.load()['clusters'] == []


def test_headers(si):
    job = {'name': 'x: y', 'steps': [], 'goal': 'scf'}
    base = {'name': 'T', 'host': 'h', 'folder': '~/s', 'cores': 48, 'hours': 1.5}
    s = cluster.script(job, cluster.check({**base, 'scheduler': 'slurm', 'header': '#SBATCH --nodes=2'}))
    assert '--time=1:30:00' in s and s.count('--nodes') == 1 and 'NP=48' in s
    s = cluster.script(job, cluster.check({**base, 'scheduler': 'pbs'}))
    assert '#PBS -l select=1:ncpus=48:mpiprocs=48' in s and '#PBS -l walltime=1:30:00' in s
    s = cluster.script(job, cluster.check({**base, 'scheduler': 'none'}))
    assert '#SBATCH' not in s and '#PBS' not in s


def test_quantum_espresso_shares_out_its_k_points():
    step = {
        'label': 'x',
        'cmd': ['@qe/pw.x', '-in', 'a.in'],
        'out': 'a.out',
        'mpi': True,
        'pools': 6,
        'kind': 'pw',
    }
    text = runner.shell({'name': 'x', 'steps': [step], 'cores': 4}, [], (), 48)
    assert '$MPIRUN -n $NP pw.x -in a.in -nk 6 > a.out 2>> stderr.txt' in text
    assert '-nk' not in runner.shell({'name': 'x', 'steps': [step], 'cores': 4})  # cores unknown


def test_what_comes_back_stays_in_its_folder(work, tmp_path):
    import io

    d = tmp_path / 'job'
    d.mkdir()
    write_json(str(d / 'job.json'), {'mine': 1})
    out = io.BytesIO()
    with tarfile.open(fileobj=out, mode='w:gz') as t:
        for name in ('../evil', '/abs', 'job.json', 'sub/fine.txt', 'link'):
            m = tarfile.TarInfo(name)
            m.size = 0 if name == 'link' else 2
            if name == 'link':
                m.type, m.linkname = tarfile.SYMTYPE, '/etc/passwd'
            t.addfile(m, io.BytesIO(b'{}'))
    cluster.unpack(b'Welcome!\n' + out.getvalue(), str(d))
    assert sorted(
        os.path.relpath(os.path.join(r, f), tmp_path) for r, _, fs in os.walk(tmp_path) for f in fs
    ) == [
        'job/job.json',
        'job/sub/fine.txt',
    ]
    assert read_json(str(d / 'job.json')) == {'mine': 1}
    with pytest.raises(cluster.Trouble):
        cluster.unpack(b'nothing useful', str(d))


def test_a_list_with_two_equal_names(work):
    c = settle()
    with pytest.raises(ValueError):
        cluster.save([c, c])
