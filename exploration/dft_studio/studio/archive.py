"""Everything a person has made with Studio in one file, and back again: runs, own materials, own entries, kept rates, clusters.

The file is an ordinary .zip with the folders of the work folder, and backup.json, which says what it is. It serves as a safety copy and as the
way to another computer. Bringing one back only adds: nothing that is already there is changed. Programs and pseudopotentials are not part of
it; the app has its own."""

import json
import os
import re
import shutil
import tempfile
import time
import zipfile

from . import cluster, config, rate_book, runner
from .files import read_json, write_json

KIND = 'DFT Studio backup'
LARGE = 100e6  # bytes: no page needs a larger file
WAVES = ('.gpw', '_WFK', '.wfc', '.chk')  # endings of files with wave functions, which no page needs either
SCRATCH = ('tmp', 'states')  # working folders of the programs
PLACES = (  # what a backup may hold, and nothing else
    ('runs', r'jobs/([A-Za-z0-9_-][A-Za-z0-9_.-]{3,79})/.+'),
    ('materials', r'user_materials/(usr-[A-Za-z0-9-]+)\.json'),
    ('own', r'own/(?:functionals|models)/(own[-_][a-z0-9_-]{1,60})\.json'),
    ('own', r'own/calculations/(own[-_][a-z0-9_-]{1,60})\.py'),
)


def _files():
    """(path on this computer, name in the backup) of everything that belongs in one."""
    for top in ('jobs', 'user_materials', 'own'):
        for folder, inside, names in os.walk(os.path.join(config.WORK, top)):
            inside[:] = sorted(x for x in inside if x not in SCRATCH)
            for n in sorted(names):
                path = os.path.join(folder, n)
                name = os.path.relpath(path, config.WORK).replace(os.sep, '/')
                if kind_of(name) and not n.endswith(('.tmp', *WAVES)):
                    yield path, name


def kind_of(name):
    """(kind, id) of a file by its name in the backup, or None when it does not belong in one. Files with the same id come back together."""
    parts = name.split('/')
    if '\\' in name or any(p in ('', '.', '..') for p in parts):
        return None
    for kind, pattern in PLACES:
        m = re.fullmatch(pattern, name)
        if m and not (kind == 'runs' and runner.is_example(m[1])):  # an example is a part of the program
            return kind, m[1] if kind == 'runs' else name  # a functional and a model may have the same id
    return None


def contents():
    """What there is to save: how many of each kind, and how many bytes a backup reads."""
    found, size = {'runs': set(), 'materials': set(), 'own': set()}, 0
    for path, name in _files():
        kind, i = kind_of(name)
        found[kind].add(i)
        try:
            n = os.path.getsize(path)
        except OSError:  # a file of a run that is going on
            continue
        size += n if n < LARGE else 0
    return {**{k: len(v) for k, v in found.items()}, 'rates': len(rate_book.entries()), 'bytes': size}


def write(out):
    """Write a backup into the stream `out`, which need not be able to go back."""
    with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED, compresslevel=3, strict_timestamps=False) as z:
        about = {'kind': KIND, 'version': 1, 'made': time.time(), 'clusters': config.load()['clusters']}
        z.writestr('backup.json', json.dumps({**about, 'rates': rate_book.entries()}))
        for path, name in _files():
            try:
                if os.path.getsize(path) < LARGE:
                    z.write(path, name)
            except (FileNotFoundError, PermissionError):  # a run that is going on has removed it
                continue


def restore(path):
    """Add what a backup holds and this computer does not have. Returns {runs, materials, own, rates, clusters: added, kept: already there}."""
    try:
        z = zipfile.ZipFile(path)
        about = json.loads(z.read('backup.json'))
    except (zipfile.BadZipFile, KeyError, ValueError, OSError):
        about = None
    if not isinstance(about, dict) or about.get('kind') != KIND:
        raise ValueError(
            'This file is not a backup of DFT Studio. Results of a calculation are opened on the page Runs.'
        )
    with z, tempfile.TemporaryDirectory(prefix='restore-', dir=_ready(config.WORK)) as t:
        parts = {}
        for m in z.infolist():
            found = kind_of(m.filename)
            if found and not m.is_dir():
                parts.setdefault(found, []).append(m)
        new = {k: L for k, L in parts.items() if not os.path.exists(_place(*k, L[0].filename))}
        size, free = sum(m.file_size for L in new.values() for m in L), shutil.disk_usage(config.WORK).free
        if size > 0.95 * free:
            raise ValueError(
                f'The backup needs {size / 1e9:.1f} GB, and only {free / 1e9:.1f} GB are free here.'
            )
        count = {'runs': 0, 'materials': 0, 'own': 0, 'kept': len(parts) - len(new)}
        for (kind, i), L in new.items():
            for m in L:
                to = os.path.join(t, *m.filename.split('/'))
                os.makedirs(os.path.dirname(to), exist_ok=True)
                with z.open(m) as a, open(to, 'wb') as b:
                    shutil.copyfileobj(a, b, 1 << 20)
            here = os.path.join(t, 'jobs', i) if kind == 'runs' else to
            if kind == 'runs' and not _settled(here, max(m.date_time for m in L)):
                continue
            place = _place(kind, i, L[0].filename)
            _ready(os.path.dirname(place))
            os.rename(here, place)  # in one step: no page ever sees half a run
            count[kind] += 1
    count['rates'] = rate_book.add(about.get('rates') or [])
    count['clusters'] = _clusters(about.get('clusters') or [])
    return count


def _ready(folder):
    os.makedirs(folder, exist_ok=True)
    return folder


def _place(kind, i, name):
    return os.path.join(config.JOBS, i) if kind == 'runs' else os.path.join(config.WORK, *name.split('/'))


def _settled(d, last):
    """A run that was going on when the backup was made is a stopped one here. False: this is no run at all. last: date of its newest file."""
    s = read_json(os.path.join(d, 'state.json'))
    if not isinstance(read_json(os.path.join(d, 'job.json')), dict) or not isinstance(s, dict):
        return False
    if s.get('status') in runner.LIVE:
        s = {k: v for k, v in s.items() if k not in ('pid', 'child', 'remote')}
        write_json(
            os.path.join(d, 'state.json'), dict(s, status='stopped', finished=time.mktime((*last, 0, 0, -1)))
        )
    return True


def _clusters(L):
    have = config.load()['clusters']
    names = {c['name'] for c in have}
    new = [c for c in L if isinstance(c, dict) and c.get('name') not in names]
    if new:
        try:
            cluster.save(have + new)
        except (ValueError, KeyError, TypeError):
            return 0
    return len(new)
