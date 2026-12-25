"""Where things live and which programs are available. Everything can be overridden by environment variables or config.json in the work folder."""

import contextlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading

from . import REPO

PY = '@python'  # placeholder in command lists: the Python that has GPAW


def _work():
    v = os.environ.get('DFT_STUDIO_DIR')
    if v:
        return os.path.abspath(os.path.expanduser(v))
    from dmtargets.paths import WORK as project_work

    return os.path.join(project_work, 'dft_studio')


WORK = _work()
JOBS, USER = os.path.join(WORK, 'jobs'), os.path.join(WORK, 'user_materials')
TRASH = os.path.join(WORK, 'deleted')
CONFIG = os.path.join(WORK, 'config.json')
EXAMPLES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'examples')
DEFAULTS = {
    'python_gpaw': '',
    'qe_bin': '',
    'abinit': '',
    'mpirun': '',
    'cores': 0,
    'pseudo_dirs': [],
    'max_parallel_jobs': 1,
    'mp_api_key_env': 'MP_API_KEY',
    'clusters': [],  # studio/cluster.py
}


_CHANGE = threading.Lock()


def _kept():
    """The settings in the file, or None if a person has edited it so that it cannot be read."""
    try:
        with open(CONFIG, encoding='utf-8') as f:
            c = json.load(f)
    except FileNotFoundError:
        return {}
    except (OSError, ValueError):
        return None
    return c if isinstance(c, dict) else None


def load():
    return {**DEFAULTS, **{k: v for k, v in (_kept() or {}).items() if k in DEFAULTS}}


def store(new):
    """Change some settings. A file that cannot be read is set aside, not written over: it may hold clusters that took time to enter."""
    with _CHANGE:
        if _kept() is None:
            os.replace(CONFIG, CONFIG + '.unreadable')
        c = load()
        c.update({k: v for k, v in new.items() if k in DEFAULTS})
        os.makedirs(WORK, exist_ok=True)
        with open(CONFIG + '.tmp', 'w', encoding='utf-8') as f:
            json.dump(c, f, indent=1)
        os.replace(CONFIG + '.tmp', CONFIG)
        return c


def cores():
    """Cores per calculation: the setting, or all physical cores (the fast ones of a Mac)."""
    return int(load()['cores'] or 0) or cores_found()


def cores_found():
    try:
        out = subprocess.run(['lscpu', '-p=CORE,SOCKET'], capture_output=True, text=True, timeout=5).stdout
        k = len({x for x in out.splitlines() if x and x[0] != '#'})
        if k:
            return min(k, len(os.sched_getaffinity(0)))
    except (OSError, subprocess.SubprocessError, AttributeError):
        pass
    # a Mac: the fast cores alone, where it has two kinds. All processes of a run wait for the slowest one.
    for name in ('hw.perflevel0.physicalcpu', 'hw.physicalcpu'):
        try:
            out = subprocess.run(['sysctl', '-n', name], capture_output=True, text=True, timeout=5).stdout
        except (OSError, subprocess.SubprocessError):
            break
        if out.strip().isdigit() and int(out) > 0:
            return int(out)
    return os.cpu_count() or 1


def python_gpaw():
    c = load()['python_gpaw'] or os.environ.get('DFT_STUDIO_GPAW_PYTHON')
    return os.path.expanduser(c) if c else sys.executable


def qe_bin():
    """Folder with pw.x: setting, then $QE_BIN (as in scripts/env.sh), then the PATH, then this Python environment."""
    for d in (
        load()['qe_bin'],
        os.environ.get('QE_BIN'),
        os.path.dirname(shutil.which('pw.x') or ''),
        os.path.dirname(sys.executable),
        os.path.expanduser(os.path.join(os.environ.get('DMT_OPT', '~/opt'), 'qe', 'bin')),
    ):
        if d and os.path.exists(os.path.join(os.path.expanduser(d), 'pw.x')):
            return os.path.abspath(os.path.expanduser(d))
    return ''


def abinit():
    c = load()['abinit'] or shutil.which('abinit') or os.path.join(os.path.dirname(sys.executable), 'abinit')
    return os.path.expanduser(c) if os.path.exists(os.path.expanduser(c)) else ''


def wannier90():
    """wannier90.x: next to pw.x, on the PATH, or in this Python environment."""
    for d in (qe_bin(), os.path.dirname(sys.executable), os.path.dirname(python_gpaw())):
        if d and os.path.exists(os.path.join(d, 'wannier90.x')):
            return os.path.join(d, 'wannier90.x')
    return shutil.which('wannier90.x') or ''


def program_folders():
    """The folders of the programs that Studio knows, for calculations of a person that start them by name."""
    found = [
        qe_bin(),
        os.path.dirname(wannier90()),
        os.path.dirname(abinit()),
        os.path.dirname(sys.executable),
    ]
    return [d for d in dict.fromkeys(found) if d]


def qe_has_libxc(folder):
    """Whether pw.x was built with libxc (needed for SCAN, r2SCAN, TB09 and every functional chosen from the libxc list)."""
    try:
        with open(os.path.join(folder, 'pw.x'), 'rb') as f:
            return b'Libxc is not linked' not in f.read()
    except OSError:
        return False


def mpirun(program_dir=''):
    """Launcher as a list. The one next to the program is preferred: mixing MPI libraries is the most common silent failure."""
    c = load()['mpirun'] or os.environ.get('DMT_MPIRUN')
    if c:
        return c.split()
    for d in (program_dir, os.path.dirname(sys.executable)):
        if d and os.path.exists(os.path.join(d, 'mpirun')):
            return _root_ok(os.path.join(d, 'mpirun'))
    w = shutil.which('mpirun')
    return _root_ok(w) if w else []


def _root_ok(exe):
    try:
        v = subprocess.run([exe, '--version'], capture_output=True, text=True, timeout=20).stdout
    except (OSError, subprocess.SubprocessError):
        return [exe]
    if 'Open MPI' in v:
        return (
            [exe]
            + (['--allow-run-as-root'] if hasattr(os, 'geteuid') and os.geteuid() == 0 else [])
            + ['--bind-to', 'none']
        )
    return [exe]


def pseudodojo():
    """The folder of the complete set of pseudopotentials. The app brings it along and says where (app/start.sh)."""
    return os.environ.get('DFT_STUDIO_PSEUDODOJO') or os.path.join(WORK, 'pseudodojo')


def pseudo_dirs():
    import glob

    L = (
        [os.path.expanduser(d) for d in load()['pseudo_dirs']]
        + [os.path.join(WORK, 'pseudo')]
        + ([os.environ['ESPRESSO_PSEUDO']] if os.environ.get('ESPRESSO_PSEUDO') else [])
        + sorted(glob.glob(os.path.join(REPO, 'dft', '*', 'pseudo')))
        + [pseudodojo()]
    )
    return [d for d in dict.fromkeys(L) if os.path.isdir(d)]


_ENG = None
_ASK = threading.Lock()


def engines(refresh=False):
    """{engine: {ok, version, where, why}}; asking a program for its version takes a second, so the answer is remembered."""
    global _ENG
    with _ASK:  # one request asks, the others wait for its answer
        if _ENG is None or refresh:
            _ENG = _find_engines()
        return _ENG


def _find_engines():
    out = {}
    py = python_gpaw()
    try:
        r = subprocess.run(
            [
                py,
                '-c',
                'import gpaw; from importlib.util import find_spec; print("VERSION", gpaw.__version__, bool(find_spec("phono3py")))',
            ],
            capture_output=True,
            text=True,
            timeout=90,
        )
        v = [x.split()[1] for x in r.stdout.splitlines() if x.startswith('VERSION')]
        out['gpaw'] = {
            'ok': bool(v),
            'version': v[0] if v else '',
            'phono3py': 'True' in r.stdout,
            'where': py,
            'why': ''
            if v
            else 'GPAW is not installed in this Python. Install: conda install -c conda-forge gpaw, or pip install gpaw (see README.md).',
        }
    except (OSError, subprocess.SubprocessError) as e:
        out['gpaw'] = {'ok': False, 'version': '', 'where': py, 'why': str(e)}
    q = qe_bin()
    out['qe'] = {
        'ok': bool(q),
        'version': '',
        'where': q,
        'why': ''
        if q
        else 'pw.x was not found. Set the folder in Settings, or run: bash scripts/install.sh dft',
    }
    if q:
        try:
            r = subprocess.run(
                [os.path.join(q, 'pw.x'), '-inp', '/dev/null'],
                capture_output=True,
                timeout=30,
                cwd=tempfile.gettempdir(),
            )
            t = r.stdout.decode(errors='replace')
            i = t.find('PWSCF v.')
            out['qe']['version'] = t[i + 8 :].split()[0] if i > 0 else ''
        except (OSError, subprocess.SubprocessError):
            pass
    out['builtin'] = {'ok': True, 'version': '', 'where': 'part of Studio', 'why': ''}
    a = abinit()
    out['abinit'] = {
        'ok': bool(a),
        'version': '',
        'where': a,
        'why': '' if a else 'abinit was not found. Install: conda install -c conda-forge abinit',
    }
    if a:
        with contextlib.suppress(OSError, subprocess.SubprocessError):
            said = subprocess.run([a, '--version'], capture_output=True, text=True, timeout=30).stdout
            # MPI may have something to say before it
            found = re.search(r'^(\d+\.\d+[\w.-]*)\s*$', said, re.MULTILINE)
            out['abinit']['version'] = found[1] if found else ''
    out['vasp'] = {
        'ok': False,
        'version': '',
        'where': '',
        'why': 'Studio writes VASP inputs; it does not run them.',
        'export': True,
    }
    m = mpirun(q or os.path.dirname(py))
    out['_mpi'] = {
        'ok': bool(m),
        'where': ' '.join(m),
        'why': '' if m else 'No mpirun found: runs use one core.',
    }
    return out
