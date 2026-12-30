"""Runs on another computer, over the user's own ssh.

Studio never sees a password: it calls the `ssh` program of this computer with BatchMode, so the login must work without a question (a key in
ssh-agent, or an open connection that ssh shares, see ControlMaster in `man ssh_config`). For every run it

    1. packs the job folder and unpacks it in the work folder on the other side,
    2. hands run.sh to the scheduler there (Slurm, PBS, or none: a plain process),
    3. asks now and then how it goes, and copies the small files that the page of a run reads,
    4. fetches results.tgz at the end.

A run keeps its place in job.json ('cluster': name) and in state.json ('remote': {cluster, job, dir, queue, seen, trouble}). What the user enters
(host, folder, header lines) is checked here before it reaches a command line."""

import contextlib
import io
import os
import re
import shlex
import subprocess
import tarfile
import threading
import time

from . import config, runner
from .files import read_json, write_json

SCHEDULERS = {'slurm': 'Slurm', 'pbs': 'PBS', 'none': 'No queue'}
EVERY = 45  # s between two questions to a cluster
PATIENCE = 90  # s: a job that left the queue without a result is given this long to show its files
LIVE_FILES = 8  # MB: larger files are only fetched at the end
TIMEOUT = 60
ASKED = {}  # {cluster: time of the last question}
BUSY = threading.Lock()


class Trouble(ValueError):
    """The other computer did not do what was asked; the text is for the user."""


# ---------------------------------------------------------------- the list of clusters
def check(c):
    """A cluster as entered in Settings -> a clean record. Raises ValueError with a sentence for the user."""
    name = str(c.get('name') or '').strip()
    host = str(c.get('host') or '').strip()
    folder = str(c.get('folder') or '~/dft_studio').strip().rstrip('/')
    if not re.fullmatch(r'[\w][\w .-]{0,39}', name):
        raise ValueError('Give the cluster a short name: letters, digits, spaces.')
    if not re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.@-]{0,200}', host):
        raise ValueError(
            'The address must look like name@login.example.edu, or be a name from your ~/.ssh/config.'
        )
    if not re.fullmatch(r'(~|/)[A-Za-z0-9_./-]*', folder) or '..' in folder:
        raise ValueError('The folder must start with ~/ or / and contain only letters, digits and . _ - /')
    if c.get('scheduler') not in SCHEDULERS:
        raise ValueError('Choose Slurm, PBS or no queue.')
    cores = int(16 if c.get('cores') in (None, '') else c['cores'])
    if not 1 <= cores <= 4096:
        raise ValueError('Cores per run: between 1 and 4096.')
    hours = float(24 if c.get('hours') in (None, '') else c['hours'])
    if not 0 < hours <= 1000:
        raise ValueError('Give the time limit in hours, up to 1000.')
    lines = lambda k: '\n'.join(x.rstrip() for x in str(c.get(k) or '').replace('\r', '').splitlines())[:4000]  # noqa: E731
    return {
        'name': name,
        'host': host,
        'folder': folder,
        'scheduler': c['scheduler'],
        'cores': cores,
        'hours': hours,
        'header': lines('header'),
        'setup': lines('setup'),
    }


def find(name):
    for c in config.load()['clusters']:
        if c['name'] == name:
            return c
    raise ValueError(f'There is no cluster called {name} in Settings any more.')


def save(L):
    """Store the whole list. Two clusters cannot share a name: runs remember theirs by it."""
    L = [check(c) for c in L]
    if len({c['name'] for c in L}) < len(L):
        raise ValueError('Two clusters have the same name.')
    config.store({'clusters': L})
    return L


# ---------------------------------------------------------------- talking to it
def ssh(c, command, data=b'', timeout=TIMEOUT, login=False):
    """Run bash commands on the cluster and return what they print, as bytes. login: with the user's own set-up (PATH, modules)."""
    program = shlex.split(os.environ.get('DFT_STUDIO_SSH') or 'ssh')
    args = [*program, '-o', 'BatchMode=yes', '-o', f'ConnectTimeout={min(20, timeout)}', c['host']]
    args.append(f'bash {"-lc" if login else "-c"} {shlex.quote(command)}')
    try:
        r = subprocess.run(args, input=data, capture_output=True, timeout=timeout)
    except FileNotFoundError:
        raise Trouble('The program ssh was not found on this computer.') from None
    except subprocess.TimeoutExpired:
        raise Trouble(f'{c["name"]} did not answer within {timeout} s.') from None
    if r.returncode:
        raise Trouble(_explain(c, r.returncode, r.stderr.decode(errors='replace')))
    return r.stdout


def _explain(c, code, text):
    last = next((x.strip() for x in reversed(text.splitlines()) if x.strip()), '')
    if code == 255:
        if 'ost key verification' in text:
            return (
                f'This computer does not know {c["host"]} yet. Log in once in a terminal and confirm its key.'
            )
        if 'ermission denied' in text or 'uthentication' in text:
            return (
                f'{c["name"]} wants a password or a code before it lets you in. Studio never handles those: '
                'log in once in a terminal with a shared connection, or load a key into ssh-agent. The guide shows how.'
            )
        return f'No connection to {c["host"]}: {last or "ssh gave no reason"}'
    return last or f'A command on {c["name"]} ended with code {code}.'


def place(c, *parts):
    """A path on the cluster, safe to paste into a shell command; ~ is left for the shell there."""
    p = '/'.join((c['folder'], *parts))
    return '~/' + shlex.quote(p[2:]) if p.startswith('~/') else '~' if p == '~' else shlex.quote(p)


LOOK = 'for p in sbatch qsub mpirun srun gpaw pw.x abinit wannier90.x python3; do echo "$p=$(command -v $p)"; done'


def test(c):
    """What a login finds: {programs: {name: path}, missing: [sentences]}."""
    c = check(c)
    # the set-up lines run first, as they do in a job; what they print does not count
    lines = [f'mkdir -p {place(c)} || exit 1', '{', c['setup'] or ':', '} > /dev/null 2>&1', 'echo @@', LOOK]
    text = ssh(c, '\n'.join(lines), login=True).decode(errors='replace').split('@@\n')[-1]
    found = dict(x.split('=', 1) for x in text.splitlines() if '=' in x)
    need = {'slurm': 'sbatch', 'pbs': 'qsub'}.get(c['scheduler'])
    missing = []
    if need and not found.get(need):
        missing.append(
            f'{need} was not found: this computer does not seem to use {SCHEDULERS[c["scheduler"]]}.'
        )
    if not found.get('gpaw') and not found.get('pw.x'):
        missing.append(
            'Neither gpaw nor pw.x was found. Load them in the set-up lines, for example with "module load".'
        )
    return {'programs': {k: v for k, v in found.items() if v}, 'missing': missing}


# ---------------------------------------------------------------- one run
def script(job, c):
    """run.sh for this cluster: the usual script with its own header, set-up and number of cores."""
    h, m = divmod(round(60 * c['hours']), 60)
    title = re.sub('[^A-Za-z0-9]+', '-', job['name'])[:30].strip('-') or 'studio'
    own = c['header'].splitlines()
    if c['scheduler'] == 'slurm':
        head = [
            f'--ntasks={c["cores"]}',
            f'--time={h}:{m:02d}:00',
            f'--job-name={title}',
            '--output=wrapper.log',
        ]
        if not re.search(r'--nodes|-N\b', c['header']):
            head.append('--nodes=1')
        head = [f'#SBATCH {x}' for x in head]
    elif c['scheduler'] == 'pbs':
        head = [f'-N {title[:15]}', f'-l walltime={h}:{m:02d}:00', '-j oe', '-o wrapper.log']
        if not re.search('select=|nodes=', c['header']):
            head.append(f'-l select=1:ncpus={c["cores"]}:mpiprocs={c["cores"]}')
        head = [f'#PBS {x}' for x in head]
    else:
        head = []
    return runner.shell(job, head + own, c['setup'].splitlines(), c['cores'])


def _pack(d):
    out = io.BytesIO()
    with tarfile.open(fileobj=out, mode='w:gz') as t:
        for r, ds, fs in os.walk(d):
            ds[:] = [x for x in ds if x not in ('tmp', 'states')]
            for f in fs:
                p = os.path.join(r, f)
                ours = ('state.json', 'wrapper.log', 'results.json', 'progress.json', 'results.tgz')
                if not (r == d and f in ours) and os.path.getsize(p) < 200e6:
                    t.add(p, os.path.relpath(p, d))
    return out.getvalue()


SUBMIT = {
    'slurm': 'sbatch --parsable run.sh',
    'pbs': 'qsub run.sh',
    # setsid: a process group of its own, so that all of the run can be stopped
    'none': '{ setsid nohup bash run.sh > wrapper.log 2>&1 < /dev/null & echo $!; }',
}


def submit(jid):
    """Copy a job folder to its cluster and hand it to the queue."""
    d = runner.folder(jid)
    job = read_json(os.path.join(d, 'job.json'))
    c = find(job['cluster'])
    with open(os.path.join(d, 'run.sh'), 'w', encoding='utf-8', newline='\n') as f:
        f.write(script(job, c))
    os.chmod(os.path.join(d, 'run.sh'), 0o755)
    there = place(c, jid)
    old = ' '.join(runner.EARLIER)
    ssh(c, f'mkdir -p {there} && cd {there} && rm -f {old} && tar xzf -', _pack(d), 600)
    answer = ssh(c, f'cd {there} && {SUBMIT[c["scheduler"]]}', login=True).decode(errors='replace')
    number = re.findall(r'^\s*(\d[\w.\[\]-]*)', answer, re.M)
    if not number:
        raise Trouble(f'The queue of {c["name"]} gave no job number: {answer.strip()[-200:]}')
    now = time.time()
    s = {
        'status': 'queued',
        'created': job['created'],
        'nsteps': len(job['steps']),
        'step': 0,
        'remote': {'cluster': c['name'], 'job': number[-1], 'queue': 'waiting', 'sent': now, 'seen': now},
    }
    if c['scheduler'] == 'none':
        s.update(status='running', started=now)
    p = os.path.join(d, 'state.json')
    if (read_json(p, {}) or {}).get('status') == 'stopped':  # while it was being sent
        cancel(s)
        return
    write_json(p, s)


# shell: Q becomes waiting, running, gone, or unknown when the queue itself does not answer
ASK = {
    'slurm': (
        'L=$(squeue -h -u "$(id -un)" -o "%i %T" 2>/dev/null) || L="?"',
        'S=$(echo "$L" | sed -n "s/^$J //p" | head -1); case "$L/$S" in "?"/*) Q=unknown;; */PENDING|*/CONFIGURING|*/SUSPENDED|*/REQUEUED) Q=waiting;; */) Q=gone;; *) Q=running;; esac',
    ),
    'pbs': (
        ':',
        'L=$(qstat -f "$J" 2>&1); S=$(echo "$L" | sed -n "s/.*job_state = //p" | head -1); case "$S" in Q|H|W|T) Q=waiting;; C|F|X) Q=gone;; "") Q=unknown; echo "$L" | grep -qi "unknown job\\|has finished" && Q=gone;; *) Q=running;; esac',
    ),
    'none': (':', 'if kill -0 "$J" 2>/dev/null; then Q=running; else Q=gone; fi'),
}


def look(c, jobs):
    """How the runs {id: job number} of one cluster stand: {id: (queue, exit code or None, step, start, end)}. One login for all.
    start, end: seconds on the clock of the cluster, None while they are ahead."""
    before, each = ASK[c['scheduler']]
    lines = [before]
    for jid, number in jobs.items():
        lines += [
            f'J={shlex.quote(number)}; {each}',
            f'if cd {place(c, jid)} 2>/dev/null; then echo "@@ {jid} $Q $(cat .step 2>/dev/null || echo 0) $(cat .finished 2>/dev/null || echo -)" $(cat .times 2>/dev/null); '
            f'else echo "@@ {jid} lost 0"; fi',
        ]
    text = ssh(c, '\n'.join(lines), login=True).decode(errors='replace')
    out = {}
    for jid, queue, step, code, *times in re.findall(
        r'^@@ (\S+) (\w+) (\d+)(?: (\d+))?(?: -)?(?: (\d+))?(?: (\d+))?', text, re.M
    ):
        out[jid] = queue, int(code) if code else None, int(step), *(int(t) if t else None for t in times)
    return out


SMALL = f'find . -maxdepth 1 -type f -size -{LIVE_FILES}M \\( -name "*.json" -o -name "*.txt" -o -name "*.out" -o -name wrapper.log \\) ! -name job.json'
CUT_OFF = (
    'find . -type f -size -20M ! -path "./pseudo/*" ! -path "./states/*" ! -path "./tmp/*" ! -name "*.gpw"'
)
TAR = '-print0 | tar czf - --null -T -'


def fetch(c, jid, final=False):
    """Copy what the page of a run reads. final: everything that run.sh packed; otherwise the small files."""
    command = f'{SMALL} {TAR}'
    if final:  # a run that was cut off had no chance to pack
        command = f'if [ -f results.tgz ]; then cat results.tgz; else {CUT_OFF} {TAR}; fi'
    unpack(ssh(c, f'cd {place(c, jid)} && {command}', timeout=900 if final else 120), runner.folder(jid))


OURS = ('job.json', 'state.json', 'run.sh')  # never replaced by what comes back


def unpack(data, d):
    """Put the files of an archive into d. Links, devices and paths that leave the folder are skipped."""
    start = data.find(b'\x1f\x8b\x08')  # some logins greet before they send
    try:
        with tarfile.open(fileobj=io.BytesIO(data[max(0, start) :]), mode='r:gz') as t:
            for m in t:
                p = os.path.normpath(m.name)
                if not m.isfile() or p.startswith(('..', '/')) or p in OURS or m.size > 2e9:
                    continue
                q = os.path.join(d, p)
                if os.path.islink(q) or not os.path.realpath(q).startswith(os.path.realpath(d) + os.sep):
                    continue
                os.makedirs(os.path.dirname(q), exist_ok=True)
                with open(q + '.part', 'wb') as f:
                    f.write(t.extractfile(m).read())
                os.replace(q + '.part', q)
    except (tarfile.TarError, EOFError, OSError) as e:
        raise Trouble(f'The files that came back could not be read: {e}') from None


def tidy(c, jid):
    """Remove wave functions and other large working files on the cluster, as runner.tidy() does here."""
    names = ' '.join(shlex.quote(x) if '*' not in x else x for x in ('tmp', 'states', *runner.LARGE))
    ssh(c, f'cd {place(c, jid)} && rm -rf -- {names}')


def cancel(s):
    """Take a run out of the queue, or stop it."""
    c = find(s['remote']['cluster'])
    J = shlex.quote(s['remote']['job'])
    ssh(
        c,
        {'slurm': f'scancel {J}', 'pbs': f'qdel {J}', 'none': f'kill -TERM -- -{J}'}[c['scheduler']],
        login=True,
    )


# ---------------------------------------------------------------- following
def follow(force=False):
    """Bring all runs on clusters up to date. The server calls it in a thread of its own, so a slow login holds up nothing else."""
    if not BUSY.acquire(blocking=False):
        return
    try:
        live = {}
        for jid in sorted(os.listdir(config.JOBS)) if os.path.isdir(config.JOBS) else ():
            s = read_json(os.path.join(config.JOBS, jid, 'state.json'), {}) or {}
            if not s.get('remote') or s.get('status') not in runner.LIVE:
                continue
            if s['remote'].get('job'):
                live.setdefault(s['remote']['cluster'], {})[jid] = s
            else:
                _send(jid, s)
        for name, jobs in live.items():
            if force or time.time() - ASKED.get(name, 0) >= EVERY:
                ASKED[name] = time.time()
                _update(name, jobs)
    finally:
        BUSY.release()


def _send(jid, s):
    try:
        submit(jid)
    except (ValueError, OSError) as e:
        s.update(
            status='failed',
            finished=time.time(),
            error={
                'title': f'Could not be sent to {s["remote"]["cluster"]}',
                'text': str(e),
                'fix': 'Test the connection in Settings, then start the run again.',
                'do': [{'label': 'Open Settings', 'to': 'settings'}],
            },
        )
        _write(jid, s)


def _update(name, jobs):
    try:
        c = find(name)
        now = look(c, {j: s['remote']['job'] for j, s in jobs.items()})
    except ValueError as e:  # no connection: the runs go on without us
        for j, s in jobs.items():
            _write(j, s, trouble=str(e))
        return
    for j, s in jobs.items():
        try:
            _one(c, j, s, *now.get(j, ('unknown', None, 0, None, None)))
        except ValueError as e:
            _write(j, s, trouble=str(e))


def _one(c, j, s, queue, code, step, start, end):
    r = s['remote']
    if start and queue != 'waiting':  # Studio may have been closed when it began
        s['started'] = min(start, time.time())
    r.update(queue=queue, seen=time.time())
    if code is None and queue in ('gone', 'lost'):
        # the last files can show up later than the end of the job
        if time.time() - r.setdefault('missing', time.time()) >= PATIENCE:
            _end(c, j, s, code, end)
            return
    else:
        r.pop('missing', None)
    if code is not None:
        _end(c, j, s, code, end)
        return
    if queue == 'running':
        if s['status'] == 'queued':
            s['status'] = 'running'
            s.setdefault('started', time.time())
        fetch(c, j)
        s['step'] = step
        steps = read_json(os.path.join(config.JOBS, j, 'job.json'))['steps']
        s['step_name'] = steps[max(0, min(step, len(steps)) - 1)]['label']
    _write(j, s)


def _write(j, s, trouble=None):
    """Save the state, unless the user stopped the run in the meantime."""
    p = os.path.join(config.JOBS, j, 'state.json')
    if (read_json(p, {}) or {}).get('status') in runner.LIVE:
        s['remote']['trouble'] = trouble
        write_json(p, s)


def _end(c, j, s, code, end):
    """The run is over: bring back its files and read them as if it had run here."""
    d = os.path.join(config.JOBS, j)
    job = read_json(os.path.join(d, 'job.json'))
    if s['remote']['queue'] != 'lost':
        fetch(c, j)  # the log goes on after the outputs were packed
        fetch(c, j, final=True)
    s.setdefault('started', s['remote']['sent'])
    steps = job['steps']
    bad = next((x for x in steps if not runner.succeeded(x, 0, os.path.join(d, x['out']))), None)
    s.update(
        finished=min(end or time.time(), time.time()),
        rc=code,
        status='done' if code == 0 and not bad else 'failed',
    )
    runner.finish(d, job, s)
    log = runner._tail(os.path.join(d, 'wrapper.log'), 4000)
    if s['status'] == 'done':
        s['progress'] = 1.0
        if not (job['params'].get('options') or {}).get('keep_files') and not s.get('collect_error'):
            with contextlib.suppress(Trouble):  # the results are here; that is what counts
                tidy(c, j)
    elif s['remote']['queue'] == 'lost':
        s['error'] = {
            'title': 'The folder of this run is gone',
            'text': f'{place(c, j)} no longer exists on {c["name"]}.',
            'fix': 'Many clusters empty their scratch disks. Choose another folder in Settings, then start the run again.',
            'do': [{'label': 'Open Settings', 'to': 'settings'}],
        }
    elif code is None or re.search('TIME LIMIT|walltime|CANCELLED', log):
        s['error'] = {
            'title': 'The cluster ended this run early',
            'text': f'{c["name"]} no longer lists job {s["remote"]["job"]}, and the run did not reach its end. '
            'Usually the time limit or the memory ran out, or somebody cancelled it.',
            'fix': 'Read the end of wrapper.log under Files. Give it more hours in Settings, or more cores.',
            'raw': '\n'.join(log.strip().splitlines()[-4:]),
        }
    else:
        from .track import explain

        reached = [x for x in steps if os.path.exists(os.path.join(d, x['out']))]
        s['error'] = explain(d, job, bad or (reached or steps)[-1], code)
    _write(j, s)
