"""Runs jobs and keeps track of them.

A job is a folder in <work>/jobs/<id>/ holding job.json (what was asked), the input files, state.json (where it is) and the outputs. The
folder is complete on its own: it can be copied to a cluster (run.sh) or watched while it runs somewhere else.

    python -m studio.runner <job folder>        runs the steps of one job (started detached by launch(), so it survives closing the browser
                                                and the server)
"""

import contextlib
import glob
import math
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import threading
import time
import traceback
import zipfile

from . import ROOT, config
from . import methods as M
from .files import one_line, read_json, write_json

LIVE = ('queued', 'running')
# what an earlier attempt left: its messages would be taken for those of the new one
EARLIER = (
    'results.json',
    'results.tgz',
    'progress.json',
    'stdout.txt',
    'stderr.txt',
    'wrapper.log',
    'CRASH',
    '.step',
    '.finished',
    '.times',
)


def folder(jid):
    if not re.fullmatch(r'[A-Za-z0-9_.-]{4,80}', jid or '') or jid.startswith('.'):
        raise ValueError('bad job id')
    return os.path.join(config.EXAMPLES if is_example(jid) else config.JOBS, jid)


def is_example(jid):
    """Finished runs that come with DFT Studio: read-only."""
    return jid.startswith('example-')


def state(d):
    s = read_json(os.path.join(d, 'state.json'), {'status': 'unknown'})
    if s.get('status') == 'running' and not s.get('remote') and not _alive(s, d):
        s = dict(read_json(os.path.join(d, 'state.json'), s))  # it may have finished between the two reads
        if s.get('status') == 'running':
            s.update(
                status='failed',
                finished=_last_sign(d),
                error={
                    'title': 'The run disappeared',
                    'text': 'Its process no longer exists: the computer was restarted, or the process was killed from outside.',
                    'fix': 'Start it again. Quantum ESPRESSO and GPAW runs begin from scratch.',
                },
            )
            write_json(os.path.join(d, 'state.json'), s)
    return s


def _last_sign(d):
    """When a run last wrote anything."""
    try:
        return max(
            x.stat().st_mtime
            for x in os.scandir(d)
            if x.name not in ('wrapper.log', 'job.json', 'notes.json')
        )
    except (OSError, ValueError):
        return time.time()


def _alive(s, d):
    pid = s.get('pid')
    if not pid:
        return time.time() - s.get('started', 0) < 20
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    # the number may have passed to another program since: its command line must name the folder of the run
    try:
        with open(f'/proc/{pid}/cmdline', 'rb') as f:
            return os.path.basename(d).encode() in f.read()
    except OSError:
        pass
    try:  # no /proc on a Mac
        out = subprocess.run(['ps', '-ww', '-o', 'command=', '-p', str(pid)], capture_output=True, timeout=5)
        return os.path.basename(d).encode() in out.stdout
    except (OSError, subprocess.SubprocessError):
        return True


# ---------------------------------------------------------------- creating
def _new_folder(base):
    """Create a job folder whose name is not taken yet. mkdir is atomic, so requests arriving together stay apart."""
    os.makedirs(config.JOBS, exist_ok=True)
    n = 1
    while True:
        jid = base if n == 1 else f'{base}-{n}'
        d = os.path.join(config.JOBS, jid)
        try:
            os.mkdir(d)
            return jid, d
        except FileExistsError:
            n += 1


def create(job, build, start=True):
    """Write a job folder from the job description and the engine's build result."""
    name = re.sub(r'[^A-Za-z0-9]+', '-', f'{job.get("formula") or "job"}-{job["goal"]}').strip('-')[:40]
    jid, d = _new_folder(time.strftime('%m%d-%H%M%S') + '-' + name)
    try:
        return _write(jid, d, job, build, start)
    except BaseException:  # a missing pseudopotential, a full disk: no half a run is left
        shutil.rmtree(d, ignore_errors=True)
        raise


def _write(jid, d, job, build, start):
    job = dict(
        job,
        id=jid,
        created=time.time(),
        meta=build.get('meta', {}),
        steps=build['steps'],
        export=bool(build.get('export')),
    )
    for f, t in build['files'].items():
        if os.path.basename(f) != f:
            raise ValueError('bad file name')
        with open(os.path.join(d, f), 'w', encoding='utf-8', newline='\n') as h:
            h.write(t)
    for p in (job['meta'].get('pseudos') or {}).values():
        os.makedirs(os.path.join(d, 'pseudo'), exist_ok=True)
        shutil.copy(p, os.path.join(d, 'pseudo', os.path.basename(p)))
    for name, source in (job['meta'].get('copies') or {}).items():  # results of an earlier run
        os.makedirs(os.path.dirname(os.path.join(d, name)), exist_ok=True)
        shutil.copy(source, os.path.join(d, name))
    for name in job['meta'].get('packages') or []:  # programs of Studio that the run needs next to its script
        shutil.copytree(
            os.path.join(ROOT, 'studio', name),
            os.path.join(d, name),
            ignore=shutil.ignore_patterns('__pycache__'),
            dirs_exist_ok=True,
        )
    from . import structures as S

    at = S.from_dict(job['structure'])
    with open(os.path.join(d, 'structure.cif'), 'w', encoding='utf-8') as h:
        h.write(S.write(at, 'cif'))
    write_json(os.path.join(d, 'job.json'), job)
    if job['steps']:
        with open(os.path.join(d, 'run.sh'), 'w', encoding='utf-8', newline='\n') as h:
            h.write(shell(job))
        os.chmod(os.path.join(d, 'run.sh'), 0o755)
    write_json(
        os.path.join(d, 'state.json'),
        {
            'status': 'exported' if job['export'] else 'queued' if start else 'draft',
            'created': job['created'],
            'nsteps': len(job['steps']),
            'step': 0,
        },
    )
    return jid


def shell(job, header=None, setup=(), cores=None):
    """The job as a plain shell script, for a terminal or a cluster. header, setup, cores: for a cluster that Studio knows (cluster.py)."""
    if header is None:
        header = [
            '#SBATCH --nodes=1',
            '#SBATCH --ntasks-per-node=16',
            '#SBATCH --time=24:00:00',
            f'#SBATCH --job-name={re.sub("[^A-Za-z0-9]+", "-", job["name"])[:30]}',
            '# Add the lines your cluster needs here (account, partition, module load ...).',
        ]
    L = [
        '#!/bin/bash',
        *header,
        f'# {one_line(job["name"])}. Written by DFT Studio. Runs the whole job without Studio.',
        '# At the end it packs the outputs into results.tgz: open that file on the Runs page to see the results there.',
        *setup,
        'set -e',
        '# a queue runs a copy of this script from somewhere else, but tells where it was submitted',
        'cd "${SLURM_SUBMIT_DIR:-${PBS_O_WORKDIR:-$(dirname "$0")}}"',
        'export OMP_NUM_THREADS=1',
        'pack() {',
        "  find . -type f -size -50M ! -path './pseudo/*' ! -name 'results.*' ! -name '.results*' ! -name '*.gpw' ! -name '*wfc*' \\",
        "    ! -name '*.mix*' ! -name 'charge-density*' ! -name '*.upf' ! -name '*.UPF' ! -name 'UNK*' -print0 > .results.list",
        '  [ -f results.json ] && printf "./results.json\\0" >> .results.list',
        '  tar czf .results.part --null -T .results.list && mv .results.part results.tgz',
        '  rm -f .results.list',
        '  echo "Outputs packed into $PWD/results.tgz"',
        '}',
        # Quantum ESPRESSO says at the end of its output whether it worked; the number it returns also tells other things
        'finished() {',
        '  if ! grep -q "JOB DONE" "$1" || grep -q "convergence NOT achieved" "$1"; then echo "$1: not finished" >&2; exit 1; fi',
        '}',
        "trap 'code=$?; pack || true; date +%s >> .times; echo $code > .finished' EXIT",
        'rm -f .finished',
        'date +%s > .times',
        f'NP={cores}' if cores else 'NP=${SLURM_NTASKS:-' + str(job.get('cores') or config.cores()) + '}',
        'MPIRUN=${MPIRUN:-mpirun}',
        '',
    ]
    for n, s in enumerate(job['steps']):
        c = s['cmd']
        a = ' '.join(c[1:]).replace('@wannier90', 'wannier90.x')
        if cores and s.get('mpi') and s.get('pools'):
            nk = int(job.get('nk_ibz') or 1) if s['pools'] is True else int(s['pools'])
            a += f' -nk {pools(cores, nk)}' if pools(cores, nk) > 1 else ''
        prog = {
            '@python': 'gpaw python',
            '@abinit': 'abinit',
            '@wannier90': 'wannier90.x',
            '@studio': 'python3',
            '@builtin': 'python3',
        }.get(c[0], c[0].replace('@qe/', ''))
        log = '' if s['out'] == 'gpaw.txt' else f' > {s["out"]}'
        if cores:  # Studio follows the run: the same files as here
            log = f'{log or " > stdout.txt"} 2>> stderr.txt'
            L.append(f'echo {n + 1} > .step')
        np = (
            f'$((NP < {nk} ? NP : {nk}))'
            if s.get('each_k') and (nk := int(job.get('nk_ibz') or 1))
            else '$NP'
        )
        line = (
            (f'$MPIRUN -n {np} {prog} {a}' if s.get('mpi') else f'{prog} {a}')
            + (' $NP' if s.get('threads') else '')
            + log
        )
        L.append(f'echo "{s["label"]}"')
        L += [f'{line} || true', f'finished {s["out"]}'] if s.get('kind') in ('pw', 'tool') else [line]
    return '\n'.join(L) + '\n'


def bundle(jid, out):
    d = folder(jid)
    skip = {'state.json', 'wrapper.log'}
    with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as z:
        for r, ds, fs in os.walk(d):
            ds[:] = [x for x in ds if x != 'tmp']
            for f in fs:
                p = os.path.join(r, f)
                with contextlib.suppress(FileNotFoundError):  # a run that is going on removes files
                    if f not in skip and os.path.getsize(p) < 100e6:
                        z.write(p, os.path.join(jid, os.path.relpath(p, d)))


# ---------------------------------------------------------------- starting and stopping
@contextlib.contextmanager
def _claimed(d):
    """One start at a time: a click, the clock of the server and a second Studio on the same work folder may all want to start a run at once."""
    mark = os.path.join(d, '.starting')
    with contextlib.suppress(OSError):
        if time.time() - os.path.getmtime(mark) > 60:  # whoever left it is gone
            os.rmdir(mark)
    try:
        os.mkdir(mark)
    except FileExistsError:
        raise ValueError('this job is being started') from None
    try:
        yield
    finally:
        with contextlib.suppress(OSError):
            os.rmdir(mark)


def launch(jid):
    d = folder(jid)
    with _claimed(d):
        return _launch(d)


def _launch(d):
    s = state(d)
    if s['status'] not in ('queued', 'draft', 'failed', 'stopped'):
        raise ValueError(f'this job is {s["status"]}')
    if (read_json(os.path.join(d, 'job.json'), {}) or {}).get('imported'):
        raise ValueError('These results were computed elsewhere: there is nothing to start.')
    for name in EARLIER:
        with contextlib.suppress(FileNotFoundError):
            os.remove(os.path.join(d, name))
    s = {
        'status': 'running',
        'created': s.get('created'),
        'started': time.time(),
        'nsteps': s.get('nsteps', 0),
        'step': 0,
    }
    write_json(os.path.join(d, 'state.json'), s)
    env = dict(
        os.environ,
        PYTHONPATH=os.pathsep.join(
            [config.HERE_PARENT] + ([os.environ['PYTHONPATH']] if os.environ.get('PYTHONPATH') else [])
        ),
    )
    try:
        with open(os.path.join(d, 'wrapper.log'), 'ab') as log:
            p = subprocess.Popen(
                [sys.executable, '-m', 'studio.runner', d],
                cwd=d,
                env=env,
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=log,
                start_new_session=True,
            )
    except OSError as e:
        error = {'title': 'The run could not be started', 'text': str(e), 'fix': 'Start it again later.'}
        write_json(os.path.join(d, 'state.json'), dict(s, status='failed', finished=time.time(), error=error))
        raise
    s = read_json(os.path.join(d, 'state.json'), s)
    if s.get('status') == 'running' and not s.get('pid'):
        s['pid'] = p.pid
        write_json(os.path.join(d, 'state.json'), s)
    return p


def stop(jid):
    d = folder(jid)
    s = state(d)
    if s.get('remote') and s['status'] in LIVE:
        from . import cluster

        if s['remote'].get('job') and any(
            c['name'] == s['remote']['cluster'] for c in config.load()['clusters']
        ):
            cluster.cancel(s)
        s.update(status='stopped', finished=time.time())
        write_json(os.path.join(d, 'state.json'), s)
        return s
    if s['status'] == 'queued':
        s.update(status='stopped', finished=time.time())
        write_json(os.path.join(d, 'state.json'), s)
        return s
    if s['status'] != 'running':
        return s
    s['status'] = 'stopped'
    s['finished'] = time.time()
    write_json(os.path.join(d, 'state.json'), s)
    try:
        pg = os.getpgid(s['pid'])
        if pg != os.getpgid(0):  # never our own group
            os.killpg(pg, signal.SIGTERM)
            time.sleep(1.0)
            os.killpg(pg, signal.SIGKILL)
    except (ProcessLookupError, PermissionError, KeyError):
        pass
    # the run may have written its own state once more just before its end
    if read_json(os.path.join(d, 'state.json'), {}).get('status') == 'running':
        write_json(os.path.join(d, 'state.json'), s)
    return s


_TICK = threading.Lock()


def tick():
    """Start queued jobs, oldest first, while there is room. Called by the server every few seconds."""
    if not os.path.isdir(config.JOBS):
        return
    with _TICK:
        J = [
            (j, state(os.path.join(config.JOBS, j)))
            for j in sorted(os.listdir(config.JOBS))
            if os.path.exists(os.path.join(config.JOBS, j, 'job.json'))
        ]
        room = int(config.load()['max_parallel_jobs']) - sum(
            s['status'] == 'running' and not s.get('remote') for _, s in J
        )
        for j, s in sorted(J, key=lambda x: x[1].get('created') or 0):
            if s['status'] == 'queued' and not s.get('remote'):
                try:
                    room -= _start(j, room)
                except Exception:  # noqa: BLE001  (one broken run must not hold up those behind it)
                    traceback.print_exc()


def _start(j, room):
    """Start the queued job j if it need not wait. Returns whether it takes up room on this computer."""
    d = os.path.join(config.JOBS, j)
    s, job = state(d), read_json(os.path.join(d, 'job.json'), {})
    if s['status'] != 'queued' or (room < 1 and not job.get('cluster')):  # it may have been stopped since
        return False

    def end(status, title, text, fix):
        error = {'title': title, 'text': text, 'fix': fix}
        write_json(os.path.join(d, 'state.json'), dict(s, status=status, finished=time.time(), error=error))
        return False

    dep = job.get('after')
    if dep:  # a step of a recipe waits for the one before it
        q = state(folder(dep))['status']
        if q in LIVE or q == 'draft':
            return False
        if q != 'done':
            return end(
                'stopped',
                'Skipped',
                f'The job it depends on ({dep}) did not finish.',
                'Fix that job, then start this one again.',
            )
        if job.get('inherit'):
            try:
                from . import workflow

                workflow.inherit(j, dep)
            except Exception as e:  # noqa: BLE001
                return end(
                    'failed',
                    'Could not use the previous result',
                    str(e),
                    'Create the job by hand from the relaxed structure.',
                )
    if job.get('cluster'):  # cluster.follow() sends it
        s['remote'] = {'cluster': job['cluster'], 'queue': 'sending'}
        write_json(os.path.join(d, 'state.json'), s)
        return False
    launch(j)
    return True


# ---------------------------------------------------------------- the wrapper process
def pools(cores, nk):
    """How many groups of k-points to work on at once: a divisor of `cores`, never more than there are k-points."""
    shared = math.gcd(cores, nk)
    if shared > 1:
        return shared
    n = min(cores, nk)
    return n if n > 0 and cores % n == 0 else 1


def _missing(c):
    """The name of the program that a step needs and that is not here, or None."""
    if c[0].startswith('@qe/') and not config.qe_bin():
        return 'Quantum ESPRESSO'
    if c[0] == '@abinit' and not config.abinit():
        return 'ABINIT'
    return 'Wannier90' if '@wannier90' in c and not config.wannier90() else None


def _command(step, cores, nk, d):
    if name := _missing(step['cmd']):
        raise ValueError(f'{name} was not found on this computer.')
    c = step['cmd'][:1] + [config.wannier90() if x == '@wannier90' else x for x in step['cmd'][1:]]
    if step.get('each_k'):  # no more processes than k-points
        cores = min(cores, nk)
    qe = config.qe_bin()
    if c[0] == '@python':
        prog = (
            [config.python_gpaw()]
            + (['-m', 'gpaw', 'python'] if step.get('mpi') and cores > 1 else [])
            + c[1:]
        )
        near = os.path.dirname(config.python_gpaw())
    elif c[0].startswith('@qe/'):
        prog = [os.path.join(qe, c[0][4:])] + c[1:]
        near = qe
    elif c[0] == '@abinit':
        prog = [config.abinit()] + c[1:]
        near = os.path.dirname(config.abinit())
    elif c[0] == '@wannier90':
        prog = [config.wannier90()] + c[1:]
        near = os.path.dirname(config.wannier90())
    elif c[0] in ('@studio', '@builtin'):  # a small helper script, or the engine that comes with Studio
        prog = [sys.executable] + c[1:]
        near = ''
    else:
        raise ValueError(f'unknown program {c[0]}')
    if step.get('threads'):  # one process that shares its work among threads
        return prog + [str(cores)]
    if not step.get('mpi') or cores < 2:
        return prog
    m = config.mpirun(near)
    if not m:
        return prog
    p = step.get(
        'pools'
    )  # k-points of this step; True in jobs written before 2026-12-22, which only know the main grid
    n = pools(cores, nk if p is True else int(p or 1))
    if n > 1:  # Quantum ESPRESSO: groups of k-points in parallel
        prog += ['-nk', str(n)]
    return m + ['-n', str(cores)] + prog


def _tail(p, n=6000):
    try:
        with open(p, 'rb') as f:
            f.seek(0, 2)
            k = f.tell()
            f.seek(max(0, k - n))
            return f.read().decode(errors='replace')
    except OSError:
        return ''


def succeeded(step, rc, output):
    """Whether a program did its work. Some return 0 after an error, others something else after success."""
    if step.get('kind') == 'pw':
        return 'JOB DONE' in _tail(output, 3000) and 'convergence NOT achieved' not in _tail(output, 60000)
    if step.get('kind') == 'tool':
        return 'JOB DONE' in _tail(output, 3000)
    if step.get('kind') == 'wannier90':
        return rc == 0 and 'Error' not in _tail(output, 3000)
    return rc == 0


def load():
    """Load all that a run needs until its end. Studio may be updated while it lasts, and old and new parts do not fit together."""
    from . import edges, engines, result_sections, result_trust, track  # noqa: F401


def main(d):
    load()
    d = os.path.abspath(d)
    sp = os.path.join(d, 'state.json')
    job = read_json(os.path.join(d, 'job.json'))
    s = read_json(sp, {})
    if s.get('status') == 'stopped':  # by a person, before this process was ready
        return 143
    s.update(status='running', pid=os.getpid(), started=s.get('started') or time.time())
    cores = int(job.get('cores') or config.cores())
    nk = int(job.get('nk_ibz') or 1)
    child = [None]

    def term(*_):
        if child[0] and child[0].poll() is None:
            child[0].terminate()
        sys.exit(143)

    signal.signal(signal.SIGTERM, term)
    write_json(sp, s)
    env = dict(os.environ, OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    env.pop('PYTHONPATH', None)
    rc = 0
    if job['goal'].startswith('own_'):  # its file may start programs, see own_tools.program()
        env['PATH'] = os.pathsep.join([env.get('PATH', ''), *config.program_folders()])
        env['STUDIO_CORES'] = str(cores)
        env['STUDIO_MPIRUN'] = shlex.join(config.mpirun(config.qe_bin()))
    if job['engine'] == 'builtin':
        from .engines import builtin

        env.update(builtin.libraries())
    if config.pseudo_dirs():
        env.setdefault('ESPRESSO_PSEUDO', os.path.join(d, 'pseudo'))
    for i, st in enumerate(job['steps']):
        s.update(step=i + 1, step_name=st['label'], step_started=time.time())
        try:
            cmd = _command(st, cores if st.get('mpi') or st.get('threads') else 1, nk, d)
        except ValueError as e:
            s.update(
                status='failed',
                finished=time.time(),
                error={
                    'title': 'Cannot start',
                    'text': str(e),
                    'fix': 'Settings shows which programs were found, and where.',
                    'do': [{'label': 'Open Settings', 'to': 'settings'}],
                },
            )
            write_json(sp, s)
            return 1
        s.setdefault('commands', []).append(' '.join(cmd))
        write_json(sp, s)
        outp = os.path.join(d, st['out'] if st['out'] != 'gpaw.txt' else 'stdout.txt')
        try:
            with open(outp, 'wb') as o, open(os.path.join(d, 'stderr.txt'), 'ab') as e:
                child[0] = p = subprocess.Popen(
                    cmd, cwd=d, env=env, stdin=subprocess.DEVNULL, stdout=o, stderr=e
                )
                s['child'] = p.pid
                write_json(sp, s)
                while p.poll() is None:
                    time.sleep(0.5 if time.time() - s['step_started'] < 20 else 3.0)
                rc = p.returncode
        except OSError as e:
            s.update(
                status='failed',
                finished=time.time(),
                error={
                    'title': 'The program could not be started',
                    'text': str(e),
                    'fix': 'Check the program locations in Settings.',
                    'do': [{'label': 'Open Settings', 'to': 'settings'}],
                },
            )
            write_json(sp, s)
            return 1
        cur = read_json(sp, s)
        if cur.get('status') == 'stopped':
            return 143
        if not succeeded(st, rc, outp):
            from .track import explain

            s.update(status='failed', finished=time.time(), rc=rc, error=explain(d, job, st, rc))
            write_json(sp, s)
            finish(d, job, s)
            return 1
    s.update(status='done', finished=time.time(), rc=0, progress=1.0)
    finish(d, job, s)
    write_json(sp, s)
    return 0


LARGE = (
    'UNK*',
    'grid.gpw',
    'gs.gpw',
    'wannier.mmn',
    'wannier.amn',
    'wannier.spn',
    'ground.gpw',
    'empty.gpw',
    'qcache_gw',
    'gw_results_GW.pckl',
    'elph_dir',
    'dyna2F',
)  # working files nobody needs once the job is done


def collected(d, job):
    """The results of a run, read from the files that its programs wrote."""
    from . import berry, edges
    from .engines import ENGINES

    r = ENGINES[job['engine']].collect(d, job)
    if job['goal'] == 'edges' and (r or {}).get('wannier'):
        r['edges'] = edges.first(job, r, d)
    if job['goal'] == 'berry' and (r or {}).get('wannier'):
        r['berry'] = berry.first(job, r, d)
    return r


def writes_all(job):
    """Whether the script of this run writes results.json itself and nothing has to be added."""
    return job['engine'] == 'gpaw' and job['goal'] not in (*M.FOLLOWED, 'stm')


def finish(d, job, s):
    """Collect results, then throw away the large scratch files (wavefunctions) unless asked to keep them. Where the results could not be read,
    the reason stays in the state, the page shows it, and every file is kept so that read_again() finds them."""
    s.pop('collect_error', None)
    if not writes_all(job):
        try:
            write_json(
                os.path.join(d, 'results.json'),
                dict(
                    collected(d, job),
                    finished=s['status'] == 'done',
                    wall_s=s['finished'] - s['started'],
                ),
            )
        except Exception as e:  # noqa: BLE001  (a parsing problem must not lose the finished run)
            s['collect_error'] = f'{type(e).__name__}: {e}'
    keep = (job['params'].get('options') or {}).get('keep_files') or s.get('collect_error')
    if not keep and s['status'] == 'done':
        tidy(d)


def read_again(d):
    """Reads the files of a finished run once more, after an earlier attempt failed. -> the state"""
    s = state(d)
    if s['status'] == 'done' and s.get('collect_error'):
        finish(d, read_json(os.path.join(d, 'job.json')), s)
        write_json(os.path.join(d, 'state.json'), s)
    return s


def tidy(d):
    """Keep the XML results of Quantum ESPRESSO; remove wave functions, densities and other large working files."""
    try:
        for f in glob.glob(os.path.join(d, 'tmp', '*.save', 'data-file-schema.xml')):
            os.makedirs(os.path.join(d, 'xml'), exist_ok=True)
            shutil.copy(f, os.path.join(d, 'xml', os.path.basename(os.path.dirname(f))[:-5] + '.xml'))
    except OSError:  # no room for the copies: then the originals stay
        return
    shutil.rmtree(os.path.join(d, 'tmp'), ignore_errors=True)
    for pattern in LARGE:
        for f in glob.glob(os.path.join(d, pattern)):
            with contextlib.suppress(OSError):
                shutil.rmtree(f) if os.path.isdir(f) else os.remove(f)


config.HERE_PARENT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
