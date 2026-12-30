"""What the lists show of finished runs, remembered in <work folder>/summaries.json.

The one number of a run can take a second to work out (spin waves, a Fermi surface), and a list needs it for every run. An entry holds as long
as the results of the run and the program itself stay the same. One thread in the background works them out, one after the other: a page can
wait for it as long as it likes and leave out what is not ready."""

import functools
import glob
import os
import queue
import threading
import time
from concurrent.futures import Future
from concurrent.futures import TimeoutError as Late

from . import config
from .files import read_json, write_json

LOCK = threading.RLock()  # for the memory; never held while something is worked out
PENDING = object()  # the answer of get() when the time is up


@functools.cache
def program():
    """A number that changes whenever a source file does."""
    here = os.path.dirname(os.path.abspath(__file__))
    return max(os.path.getmtime(p) for p in glob.glob(os.path.join(here, '**', '*.py'), recursive=True))


class Memory:
    """{results.json: value}, in memory and in a file."""

    def __init__(self, path):
        self.path, self.changed, self.work = path, False, {}  # work: {(run, stamp): what is being worked out}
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


class Worker:
    """Does what it is given in one thread that ends with the program."""

    def __init__(self):
        self.todo, self.thread = queue.SimpleQueue(), None

    def give(self, f):
        """-> the Future of f()."""
        out = Future()
        self.todo.put((out, f))
        with LOCK:
            if self.thread is None:
                self.thread = threading.Thread(target=self.run, daemon=True, name='summaries')
                self.thread.start()
        return out

    def run(self):
        while True:
            out, f = self.todo.get()
            try:
                out.set_result(f())
            except BaseException as e:  # noqa: BLE001  (whoever asked gets it)
                out.set_exception(e)


WORKER = Worker()


def get(results, work, until=None):
    """work(), or what it returned for the same results.json before. None when the file does not exist.

    until: the time.monotonic() after which PENDING is returned instead; the work goes on for the next request."""
    try:
        s = os.stat(results)
    except OSError:
        return None
    key, stamp = os.path.realpath(results), [s.st_mtime, s.st_size]
    with LOCK:
        m = _memory()
        if key in m.runs and m.runs[key]['stamp'] == stamp:
            return m.runs[key]['value']
        task = m.work.get((key, *stamp))
        if task is None:

            def remember():
                try:
                    value = work()
                    with LOCK:
                        m.runs[key] = {'stamp': stamp, 'value': value}
                        m.changed = True
                    return value
                finally:
                    with LOCK:
                        m.work.pop((key, *stamp), None)

            task = m.work[(key, *stamp)] = WORKER.give(remember)
    try:
        return task.result(None if until is None else max(0.0, until - time.monotonic()))
    except Late:
        if task.done():  # the work itself ran out of time somewhere
            raise
        return PENDING


def save():
    with LOCK:
        _memory().save()
