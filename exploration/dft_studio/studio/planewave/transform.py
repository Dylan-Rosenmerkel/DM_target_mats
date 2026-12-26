"""From plane waves to the grid in real space and back, with matrix products instead of fast Fourier transforms.

A state fills only a small ball in the middle of the box of all waves, about 1 part in 16. A fast Fourier transform spends most of its time on the zeros
around it, and it moves through memory in long strides. Three products with small matrices, one for each direction, skip the zeros and use the
processor at its full speed. That is more arithmetic but less time, for grids of up to about 100 points along each side.

Each product leaves the direction it has dealt with at the end, so that the next one lies in memory as the processor wants it. The grid therefore
comes out as [z, x, y]; turned() puts another function into the same order."""

import math

import numpy as np

ROOT = math.sqrt(0.5)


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


class Twins:
    """Real states at a momentum k with -k = k + (a wave of the lattice), such as zero. Time reversal leaves such a k where it is, so that every state can be
    a real function of space, times exp(ikr). Its coefficients at the waves m and -m - 2k are then conjugate to each other: (a + ib) / 2^(1/2) and
    (a - ib) / 2^(1/2). a and b, the shares of a cosine and a sine, are real numbers and stand where the two waves stood. In them the whole Hamiltonian is
    real, and a transform does two states at once."""

    def __init__(self, m, k):
        twin = np.rint(-m - 2 * np.asarray(k)).astype(int)
        low = np.minimum(m.min(axis=0), twin.min(axis=0))
        size = np.maximum(m.max(axis=0), twin.max(axis=0)) - low + 1
        label, other = (np.ravel_multi_index(tuple((x - low).T), size) for x in (m, twin))
        order = np.argsort(label)
        at = order[np.minimum(np.searchsorted(label, other, sorter=order), len(m) - 1)]
        if (label[at] != other).any():
            raise ValueError('These plane waves do not come in pairs.')
        i = np.arange(len(m))
        self.a, self.b, self.alone = i[i < at], at[i < at], i[i == at]

    def waves(self, x):
        """The plane waves of states [cosine or sine, state]; of a complex x those of the real states x.real plus i times those of x.imag."""
        out = np.empty(x.shape, np.result_type(x, np.complex64))
        a, b = x[self.a] * ROOT, x[self.b] * ROOT * 1j
        out[self.a], out[self.b], out[self.alone] = a + b, a - b, x[self.alone]
        return out

    def shares(self, y):
        """The way back from waves()."""
        out = np.empty(y.shape, y.dtype)
        a, b = y[self.a] * ROOT, y[self.b] * ROOT
        out[self.a], out[self.b], out[self.alone] = a + b, (a - b) * -1j, y[self.alone]
        return out

    def slope(self, x, q):
        """The derivative along a direction in which the waves (with k) have the lengths q."""
        out = np.zeros_like(x)
        q = q[self.a].reshape(-1, *[1] * (x.ndim - 1))
        out[self.a], out[self.b] = -q * x[self.b], q * x[self.a]
        return out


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
