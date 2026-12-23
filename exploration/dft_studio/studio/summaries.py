"""What the lists show of finished runs, remembered in <work folder>/summaries.json.

The one number of a run can take a second to work out (spin waves, a Fermi surface), and a list needs it for every run. An entry holds as long
as the results of the run and the program itself stay the same."""

import functools
import glob
import os
import threading

from . import config
from .files import read_json, write_json

LOCK = threading.RLock()  # requests that arrive together wait for one answer instead of all working on it


@functools.cache
def program():
    """A number that changes whenever a source file does."""
    here = os.path.dirname(os.path.abspath(__file__))
    return max(os.path.getmtime(p) for p in glob.glob(os.path.join(here, '**', '*.py'), recursive=True))


class Memory:
    """{results.json: value}, in memory and in a file."""

    def __init__(self, path):
        self.path, self.changed = path, False
        kept = read_json(path)
        self.runs = kept['runs'] if isinstance(kept, dict) and kept.get('program') == program() else {}

    def save(self):
        """A folder that cannot be written costs time at the next start, nothing else."""
        if not self.changed:
            return
        self.runs = {p: v for p, v in self.runs.items() if os.path.exists(p)}
        self.changed = False
        try:
            os.makedirs(os.path.dirname(self.path), exist_ok=True)
            write_json(self.path, {'program': program(), 'runs': self.runs}, indent=None)
        except OSError:
            pass


@functools.cache
def _open(path):
    return Memory(path)


def _memory():
    return _open(os.path.join(config.WORK, 'summaries.json'))


def get(results, work):
    """work(), or what it returned for the same results.json before. None when the file does not exist."""
    try:
        s = os.stat(results)
    except OSError:
        return None
    key, stamp = os.path.realpath(results), [s.st_mtime, s.st_size]
    with LOCK:
        m = _memory()
        if key not in m.runs or m.runs[key]['stamp'] != stamp:
            m.runs[key] = {'stamp': stamp, 'value': work()}
            m.changed = True
        return m.runs[key]['value']


def save():
    with LOCK:
        _memory().save()
