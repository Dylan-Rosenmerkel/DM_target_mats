"""Every queue script is finished, paused or active; a new container with an empty work directory must not start finished or paused ones."""
import os
import re
import subprocess
import sys

Q = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'scripts', 'queue')


def numbers(name):
    return {int(m) for m in re.findall(r'^(\d+)', open(os.path.join(Q, name)).read(), re.M)}


def test_lists_are_disjoint_and_name_real_queues():
    f, p = numbers('finished.txt'), numbers('paused.txt')
    assert not f & p and {56, 77} <= p                                   # PCC queues on hold
    assert all(any(os.path.exists(os.path.join(Q, d, 'run_queue%d.sh' % n)) for d in ('', 'finished')) for n in f)


def test_nothing_starts_without_the_programs(tmp_path):
    e = dict(os.environ, DMT_WORK=str(tmp_path), QE_BIN=str(tmp_path / 'none'))
    out = subprocess.run(['bash', os.path.join(Q, 'resume_all.sh')], env=e, capture_output=True, text=True).stdout
    assert 'programs missing' in out and 'launched' not in out.replace('nothing launched', '')


def test_empty_work_directory_starts_only_active_queues(tmp_path):
    """Dry run: the launch line is replaced by an echo."""
    s = open(os.path.join(Q, 'resume_all.sh')).read(); a = 'setsid nohup "$s" >/dev/null 2>&1 < /dev/null 9>&- &'
    assert s.count(a) == 1
    os.makedirs(tmp_path / 'qe')
    for x in ('pw.x', 'pp.x'):
        (tmp_path / 'qe' / x).write_text(''); os.chmod(tmp_path / 'qe' / x, 0o755)
    s = s.replace(a, ':').replace('import ase, scipy', 'pass').replace('up(){', 'up(){ return 1; }; old_up(){')
    d = os.path.join(Q, '.dry_run_test.sh'); open(d, 'w').write(s)
    try:
        out = subprocess.run(['bash', d], env=dict(os.environ, PYTHON=sys.executable, DMT_WORK=str(tmp_path / 'w'), QE_BIN=str(tmp_path / 'qe')), capture_output=True, text=True).stdout
    finally:
        os.remove(d)
    started = {int(n) for n in re.findall(r'queue(\d+) launched', out)}
    done = numbers('finished.txt') | numbers('paused.txt')
    active = {int(m) for f in os.listdir(Q) for m in re.findall(r'^run_queue(\d+)\.sh$', f)} - done
    assert not started & done, started
    assert bool(started) == bool(active), (started, active)          # no active queue: nothing to start
    assert 'queue 94 finished' in open(tmp_path / 'w' / 'queue94.log').read()


def test_queue_scripts_are_executable():
    """resume_all.sh skips a script without the execute bit without a word (queue 96, 2026-12-28)."""
    import glob
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    files = glob.glob(os.path.join(here, '..', '..', 'scripts', 'queue', 'run_queue*.sh'))
    assert files and not [f for f in files if not os.access(f, os.X_OK)]
