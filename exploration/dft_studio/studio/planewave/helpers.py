"""Processes that share out the momenta of a crystal.

Threads of one Python program take turns at everything but the arithmetic inside numpy. In a large cell that is nearly all there is. In a small crystal
each product takes some microseconds, and the threads mostly wait for each other. Processes of their own do not have to. Each of them holds the
Hamiltonians and the states of some of the momenta for a whole self-consistent cycle, so that only potentials, energies and densities travel.

They are started as `python -c START` and talk through their standard input and output, the same way on every system."""

import contextlib
import functools
import itertools
import os
import pickle
import subprocess
import sys
import traceback
import weakref

import numpy as np

from .scf import Points, spins_of
from .team import ALONE

PACKAGE = __package__
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), *['..'] * (PACKAGE.count('.') + 1)))
START = f'import sys; sys.path.insert(0, {ROOT!r}); from {PACKAGE}.helpers import serve; serve()'
ONE = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')
HALF = 0.5  # work on a momentum whose states are real, over that on another one


def serve():
    """What a helper does until the first process closes the line. It gets (crystal, momenta and spins to take over or None, (function, what is the same for all momenta),
    what belongs to each of its momenta), and answers (True, result) or (False, (error, where it happened))."""
    line, answers = sys.stdin.buffer, os.fdopen(os.dup(1), 'wb')
    os.dup2(2, 1)  # what anyone prints must not get between the answers
    points = None
    while True:
        try:
            new, common, lists = pickle.load(line)
        except EOFError:
            return
        try:
            if new:
                points = None  # their memory is needed now
                crystal, more = pickle.loads(new[0])
                points = Points(crystal, new[1], spins=new[2], **more)
            f, same = pickle.loads(common)
            answer = True, f(points, *lists, **same)
        except Exception as e:  # noqa: BLE001 - the first process raises it
            answer = False, (f'{type(e).__name__}: {e}', traceback.format_exc())
        try:
            pickle.dump(answer, answers, pickle.HIGHEST_PROTOCOL)
            answers.flush()
        except OSError:  # nobody is there any more
            return


def _close(jobs):
    for job in jobs:
        for line in (job.stdin, job.stdout):
            with contextlib.suppress(OSError):  # it has ended before
                line.close()
    for job in jobs:
        try:
            job.wait(5)
        except subprocess.TimeoutExpired:
            job.kill()
            job.wait()


class Helpers:
    """So many processes. They end with this object, or with the program."""

    def __init__(self, count):
        env = {**os.environ, **dict.fromkeys(ONE, '1')}
        self.jobs = [
            subprocess.Popen(
                [sys.executable, '-c', START], stdin=subprocess.PIPE, stdout=subprocess.PIPE, env=env
            )
            for _ in range(count)
        ]
        self.close = weakref.finalize(self, _close, self.jobs)
        self.numbers, self.holding = itertools.count(1), 0  # the number of the Shared whose momenta they hold

    def points(self, crystal, k, **more):
        """Like Points(crystal, k, **more)."""
        return Shared(self, crystal, k, **more)

    def ask(self, new, common, lists):
        """The answers of all processes. new, lists: one entry for each of them, or for the first few. See serve()."""
        jobs = self.jobs[: len(lists)]
        try:
            for job, *own in zip(jobs, new, lists):
                pickle.dump((own[0], common, own[1]), job.stdin, pickle.HIGHEST_PROTOCOL)
                job.stdin.flush()
            answers = [pickle.load(job.stdout) for job in jobs]
        except (EOFError, OSError, pickle.UnpicklingError) as e:
            self.close()
            raise MemoryError(
                'A process that shared the work has ended. The usual reason is that the memory of the computer was full.'
            ) from e
        for fine, answer in answers:
            if not fine:
                raise RuntimeError(answer[0]) from RuntimeError(answer[1])
        return [answer for _, answer in answers]


def _every(f, points, *lists, **same):
    return points.every(f, *lists, **same)


class Shared:
    """The momenta of a crystal like scf.Points, with the Hamiltonians in the helpers. Whoever asks for one of them gets it made in this process."""

    def __init__(self, helpers, crystal, k, each=ALONE, **more):
        self.helpers, self.number = helpers, next(helpers.numbers)
        self.crystal, self.k, self.each, self.more = crystal, k, each, more
        real = np.abs(2 * np.array(k) - np.rint(2 * np.array(k))).max(axis=1) < 1e-9
        real &= not (crystal.real_matrix or crystal.spinor)
        count = min(len(k), len(helpers.jobs))
        self.mine, busy = [[] for _ in range(count)], np.zeros(count)
        for i in np.argsort(real, kind='stable'):  # the longer ones first
            least = int(np.argmin(busy))
            self.mine[least].append(int(i))
            busy[least] += HALF if real[i] else 1

    @functools.cached_property
    def here(self):
        return Points(self.crystal, self.k, self.each, **self.more)

    def __len__(self):
        return len(self.k)

    def __getitem__(self, i):
        return self.here[i]

    def parts(self, f, *lists, **same):
        """See Points."""
        new = [None] * len(self.mine)
        if self.helpers.holding != self.number:
            crystal = pickle.dumps((self.crystal, self.more), pickle.HIGHEST_PROTOCOL)
            spins = spins_of(self.crystal, self.k)
            new = [(crystal, [self.k[i] for i in some], [spins[i] for i in some]) for some in self.mine]
            self.helpers.holding = self.number
        common = pickle.dumps((f, same), pickle.HIGHEST_PROTOCOL)
        return self.helpers.ask(new, common, [[[x[i] for i in some] for x in lists] for some in self.mine])

    def every(self, f, *lists, **same):
        """See Points."""
        out = [None] * len(self)
        for some, found in zip(self.mine, self.parts(functools.partial(_every, f), *lists, **same)):
            for i, x in zip(some, found):
                out[i] = x
        return out
