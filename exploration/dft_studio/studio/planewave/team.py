"""The threads that share out the work of a calculation.

Momenta are solved at the same time, one on each processor. A molecule or a large cell has only one or two of them. There the work on each is divided
instead: the states for the product with H, the plane waves for products of matrices, the points of the grid for the functional. The heavy parts are
inside numpy, which lets go of Python's lock while it computes."""

import math
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np

SMALL = 2**17  # numbers: less than that is not worth dividing
LARGE = (
    2**23
)  # numbers: a search among states of this size works with nearly 1 GB, so that only one runs at a time
LOSS = 0.75  # part of the processors that work on one momentum together achieve


def together(n, cores, size=SMALL):
    """Whether n momenta are better done one after the other, each by all processors, than side by side. size: of the states of one of them, in numbers:
    small ones cannot be divided, and of large ones several at a time need too much memory."""
    speed = n / math.ceil(n / cores) if n else 0  # side by side, over that of one processor
    return speed <= 1 or size >= LARGE or (size >= SMALL and speed < LOSS * cores)


class Team:
    """each = Team(4) works like map(), with up to four tasks at the same time. A task that divides its own work in turn does it alone, since all
    others are busy."""

    def __init__(self, cores=1):
        self.cores = cores
        self.pool = ThreadPoolExecutor(cores) if cores > 1 else None
        self.here = threading.local()

    @property
    def alone(self):
        return self.pool is None or getattr(self.here, 'busy', False)

    def __call__(self, f, *lists):
        if self.alone:
            return map(f, *lists)

        def task(*x):
            self.here.busy = True
            try:
                return f(*x)
            finally:
                self.here.busy = False

        return self.pool.map(task, *lists)

    def momenta(self, f, *lists, size=SMALL):
        """For tasks that divide their own work: a few or large ones one after the other, many at the same time. size: see together()."""
        return map(f, *lists) if together(len(lists[0]), self.cores, size) else self(f, *lists)

    def worth(self, size):
        """This team, or a single one for tasks with so few numbers that threads would mostly wait for each other."""
        return self if size >= SMALL else ALONE

    def ranges(self, n, step=1):
        """[(first, last)] of nearly equal parts of n things, one for each processor. step: things that stay together."""
        edges = np.linspace(0, math.ceil(n / step), self.cores + 1).round().astype(int) * step
        return [(int(a), int(min(b, n))) for a, b in zip(edges[:-1], edges[1:]) if a < n and a < b]

    def columns(self, f, x):
        """f(x) for a function that treats every column (or pair of columns) of x on its own."""
        if self.alone or x.size < SMALL or x.shape[1] < 2 * self.cores:
            return f(x)
        parts = self(lambda r: f(x[:, r[0] : r[1]]), self.ranges(x.shape[1], 2))
        return np.concatenate(list(parts), axis=1)

    def points(self, f, *arrays):
        """The rows of f(arrays) for a function that treats every point on its own."""
        n = len(arrays[0])
        if self.alone or n < SMALL:
            return f(*arrays)
        parts = self(lambda r: f(*(x[r[0] : r[1]] for x in arrays)), self.ranges(n))
        return [np.concatenate(x) for x in zip(*parts)]

    def rows(self, f, x):
        """f(x) for a function that treats every row of x on its own and leaves the shape as it is."""
        if self.alone or x.size < SMALL:
            return f(x)
        out = np.empty(x.shape, x.dtype, order='F')

        def part(r):
            out[r[0] : r[1]] = f(x[r[0] : r[1]])

        list(self(part, self.ranges(len(x))))
        return out

    def overlap(self, a, b):
        """a^+ b"""
        if self.alone or a.size < SMALL:
            return a.conj().T @ b
        return sum(self(lambda r: a[r[0] : r[1]].conj().T @ b[r[0] : r[1]], self.ranges(len(a))))

    def times(self, a, y):
        """a y"""
        out = np.empty((len(a), y.shape[1]), np.result_type(a, y), order='F')

        def part(r):
            np.matmul(a[r[0] : r[1]], y, out=out[r[0] : r[1]])

        list(self(part, [(0, len(a))] if self.alone or a.size < SMALL else self.ranges(len(a))))
        return out


ALONE = Team()
