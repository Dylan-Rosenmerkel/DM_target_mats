"""From plane waves to the grid in real space and back, with matrix products instead of fast Fourier transforms.

A state fills only a small ball in the middle of the box of all waves, about 1 part in 16. A fast Fourier transform spends most of its time on the zeros
around it, and it moves through memory in long strides. Three products with small matrices, one for each direction, skip the zeros and use the
processor at its full speed. That is more arithmetic but less time, for grids of up to about 100 points along each side.

Each product leaves the direction it has dealt with at the end, so that the next one lies in memory as the processor wants it. The grid therefore
comes out as [z, x, y]; turned() puts another function into the same order."""

import numpy as np


class Transform:
    """For plane waves m (whole numbers, [wave, 3]) and a grid. single: in single precision, which is about twice as fast."""

    def __init__(self, m, size, single=False):
        kind = np.complex64 if single else np.complex128
        low, high = m.min(axis=0), m.max(axis=0)
        self.size, self.box = tuple(int(n) for n in size), tuple(int(n) for n in high - low + 1)
        self.at = np.ravel_multi_index(tuple((m - low).T), self.box)
        self.kind = kind
        up = [
            np.exp(2j * np.pi * np.outer(np.arange(n), np.arange(a, b + 1)) / n)
            for n, a, b in zip(self.size, low, high)
        ]
        self.up = [x.astype(kind) for x in up]
        self.down = [(x.conj().T / n).astype(kind) for x, n in zip(up, self.size)]

    def grid(self, x):
        """sum_G x(G) exp(iGr) on the grid [z, x, y], for one state."""
        (a, b, c), (p, q, r) = self.box, self.size
        y = np.zeros(a * b * c, self.kind)
        y[self.at] = x
        y = y.reshape(a, b * c).T @ self.up[0].T
        y = y.reshape(b, c * p).T @ self.up[1].T
        return (self.up[2] @ y.reshape(c, p * q)).reshape(r, p, q)

    def waves(self, y):
        """The plane waves of a function on the grid [z, x, y]: the way back."""
        (_, b, c), (p, q, r) = self.box, self.size
        y = self.down[2] @ y.reshape(r, p * q)
        y = self.down[1] @ y.reshape(c * p, q).T
        return (self.down[0] @ y.reshape(b * c, p).T).ravel()[self.at]


def turned(grid):
    """A function [x, y, z] as [z, x, y]."""
    return np.ascontiguousarray(grid.transpose(2, 0, 1))


def pairs(x):
    """States [wave, state] one by one. Real ones go in twos, as real and imaginary part: a transform costs the same for both together."""
    if np.iscomplexobj(x):
        yield from ((i, i + 1, x[:, i]) for i in range(x.shape[1]))
        return
    for i in range(0, x.shape[1], 2):
        yield (i, i + 2, x[:, i] + 1j * x[:, i + 1]) if i + 1 < x.shape[1] else (i, i + 1, x[:, i])
