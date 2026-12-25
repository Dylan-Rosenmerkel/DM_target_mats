"""Products of two sets of functions, from their values at a few points of the cell.

    w_s^*(r) f_i(r)  =  sum_p z_p(r) w_s^*(r_p) f_i(r_p)

There are far more products of states than functions that they consist of. A few hundred points are enough to tell what a product is everywhere, and the
interpolating functions z are the same for all products (Lu and Ying, J. Comput. Phys. 302, 329 (2015)). They are those with the smallest error (least
squares) for a set of products, whose sums over s and i factorise:

    sum_si w_s^*(r) f_i(r) (w_s^*(r') f_i(r'))^*  =  sum_s w_s^*(r) w_s(r')  sum_i f_i(r) f_i^*(r') .

The points are chosen one after the other where the products are still least known, which is a Cholesky decomposition of this matrix with pivots."""

import numpy as np

from . import scf

GOAL = 2e-6  # share of the squares of the products that may be missing. 1e-6 is worth about 1 meV
CHOICE = 8000  # points of the grid among which is chosen
POWER = 0.25  # how much more likely those are where the products are large
MIXED = 80  # random mixtures of the states that stand for all of them in the choice
BLOCK = 48  # points that are looked at together
ROOM = 2.5e8  # bytes for the states of the least squares


class Grid:
    """The way between plane waves and a grid of points in the cell that has room for the products of two states and one more state. Everything is in single
    precision. The transforms are three matrix products, which is faster here than a fast Fourier transform, because most of the waves are not needed.

    size: points along each direction, box: the waves of the products are -box ... box, parts: 2 for spinors. half: all coefficients are real, so
    f(-r) = f^*(r) and half of the points are enough."""

    def __init__(self, size, box, parts, half):
        self.size, self.box, self.parts, self.half = tuple(size), box, parts, half
        self.shape = (size[0] // 2 + 1, *size[1:]) if half else self.size
        self.turns = {}

    def _turn(self, reach):
        """exp(2 pi i m x / n) along each direction for the waves -reach ... reach, and the matrices of the way back."""
        reach = tuple(int(x) for x in reach)
        if reach not in self.turns:
            there = [
                np.exp(2j * np.pi * np.outer(np.arange(s), np.arange(-r, r + 1)) / n)
                for s, n, r in zip(self.shape, self.size, reach)
            ]
            back = [x.conj().T / n for x, n in zip(there, self.size)]
            if self.half:  # each point also stands for the one opposite. The points 0 and n/2 are their own
                own = 2 * np.arange(self.shape[0]) % self.size[0] == 0
                back[0] = back[0] * np.where(own, 1, 2)
                # the waves are real numbers: the first direction with the real and the imaginary parts one after the other
                there[0], back[0] = (
                    np.vstack([there[0].real, there[0].imag]),
                    np.hstack([back[0].real, -back[0].imag]),
                )
            self.turns[reach] = [
                [x.astype(np.complex64 if np.iscomplexobj(x) else np.float32) for x in y]
                for y in (there, back)
            ]
        return self.turns[reach]

    def values(self, x, reach):
        """sum_m x(m) exp(2 pi i m r) for functions x [function, wave], where the waves fill the box -reach ... reach: [function, x, y, z]."""
        A, B, C = self._turn(reach)[0]
        n, (a, b, c) = len(x), self.shape
        y = A @ x.reshape(n, A.shape[1], -1)
        if self.half:
            y = y[:, :a] + 1j * y[:, a:]
        y = B @ y.reshape(n, a, B.shape[1], -1)
        return (y.reshape(-1, C.shape[1]) @ C.T).reshape(n, a, b, c)

    def waves(self, y, reach=None):
        """The way back, to the waves of a box, that of the products unless told otherwise: [function, wave]."""
        A, B, C = self._turn(self.box if reach is None else reach)[1]
        n, (a, b, c) = len(y), self.shape
        y = (y.reshape(-1, c) @ C.T).reshape(n, a, b, -1)
        y = (B @ y).reshape(n, a, -1)
        if self.half:
            y = np.concatenate([y.real, y.imag], axis=1)
        return (A @ y).reshape(n, -1)

    @staticmethod
    def _numbers(m):
        """The smallest box that holds the plane waves m, and their numbers in it."""
        reach = np.abs(m).max(axis=0)
        return reach, (m + reach) @ [(2 * reach[1] + 1) * (2 * reach[2] + 1), 2 * reach[2] + 1, 1]

    def boxed(self, m, x):
        """Functions x [spin and wave, function] with the plane waves m: [function, spin, x, y, z]."""
        x = scf.halves(x, len(m))
        reach, numbers = self._numbers(m)
        out = np.zeros((x.shape[1], np.prod(2 * reach + 1)), np.float32 if self.half else np.complex64)
        out[:, numbers] = x.T.real if self.half else x.T
        return self.values(out, reach).reshape(-1, self.parts, *self.shape)

    def unboxed(self, y, m):
        """The way back from boxed(), but only to the plane waves m."""
        reach, numbers = self._numbers(m)
        y = np.ascontiguousarray(y).reshape(-1, *self.shape)
        return scf.joined(self.waves(y, reach)[:, numbers].T, len(y) // self.parts)


def overlap(w, x):
    """w^* x, summed over the spin, for w and x [function, spin, x, y, z], one of which may lack the first index."""
    pair = w.conj() * x
    return pair[:, 0] if pair.shape[1] == 1 else pair.sum(axis=1)


def _gram(f, g):
    """sum_i f_i(r, a) f_i^*(r', b) sum_s g_s^*(r, a) g_s(r', b), summed over the spins a and b, for f and g given on both sets of points as
    ([function, spin, r], [function, spin, r'])."""
    total = 0
    for a in range(f[0].shape[1]):
        for b in range(f[0].shape[1]):
            total = total + (f[0][:, a].T @ f[1][:, b].conj()) * (g[0][:, a].conj().T @ g[1][:, b])
    return total


def choose(f, g, most, goal):
    """Points at which the products of f and g [function, spin, point] tell what they are everywhere: (numbers of the points, share of the sum of
    their squares that is not known then)."""
    f, g = f.astype(complex), g.astype(complex)
    count = f.shape[2]
    left = sum(
        (f[:, a] * f[:, b].conj()).sum(axis=0) * (g[:, a].conj() * g[:, b]).sum(axis=0)
        for a in range(f.shape[1])
        for b in range(f.shape[1])
    ).real
    whole, most = left.sum(), min(most, count)
    L, points = np.zeros((count, most), complex, order='F'), []
    while len(points) < most and left.sum() > goal * whole:
        some = np.argpartition(-left, min(BLOCK, count - 1))[:BLOCK]
        G = (
            _gram((f, f[..., some]), (g, g[..., some]))
            - L[:, : len(points)] @ L[some, : len(points)].conj().T
        )
        first, top = len(points), left[some].max()
        while len(points) < most:
            i = int(np.argmax(left[some]))
            if left[some[i]] < top / 10:
                break
            new = G[:, i] - L[:, first : len(points)] @ L[some[i], first : len(points)].conj()
            L[:, len(points)] = new = new / np.sqrt(new[some[i]].real)
            points.append(int(some[i]))
            left = np.maximum(left - np.abs(new) ** 2, 0)
            left[points] = 0
    return np.array(points), left.sum() / whole


class Products:
    """points: numbers of the points of the grid. z [wave, point]: the waves of the interpolating functions. left: share of the squares of all products
    that they miss.

    mesh: a Grid. functions: [function, spin, x, y, z] on this grid, multiplied with their weights in the least squares. states: the filled
    states of all momenta, [(plane waves, states)]. goal: what `left` should be for functions that are the same everywhere, most: the largest number of points."""

    def __init__(self, mesh, functions, states, each=map, goal=GOAL, most=3000):
        random = np.random.default_rng(0)
        parts, size = functions.shape[1], int(np.prod(mesh.shape))
        f = functions.reshape(len(functions), parts, size)
        # states of some momenta are enough: those of the others are similar mixtures of the same functions
        most_q = max(int(ROOM / (8 * parts * size * states[0][1].shape[1])), 1)
        some = random.permutation(len(states))[:most_q]
        g = np.concatenate([mesh.boxed(*states[q]).reshape(-1, parts, size) for q in some])
        # more of them where the products are large
        both = [(np.abs(x) ** 2).sum(axis=(0, 1), dtype=float) for x in (f, g)]
        large = both[0] * both[1]
        # products close to the atoms are large where they are. The same share of them is a larger error of an energy
        goal = goal * both[0].mean() * both[1].mean() / large.mean()
        large = large**POWER
        choice = np.sort(random.choice(size, min(CHOICE, size), replace=False, p=large / large.sum()))
        mix = random.normal(size=(MIXED, len(g))).astype(np.float32)
        mixed = np.tensordot(mix, g[..., choice], 1) if len(g) > MIXED else g[..., choice]
        found, self.left = choose(f[..., choice], mixed, most, goal)
        self.points = choice[found]
        f_at, g_at = f[..., self.points].astype(complex), g[..., self.points].astype(complex)

        def column(p):
            """The products with those at the points p: as waves, and at the points."""
            y = _gram((f, f_at[..., p]), (g, g_at[..., p]))
            return mesh.waves(y.T.reshape(-1, *mesh.shape)), y[self.points]

        pieces = np.array_split(np.arange(len(self.points)), max(len(self.points) // 32, 1))
        waves, S = zip(*each(column, pieces))
        S = np.hstack(S)
        scale = 1 / np.sqrt(S.diagonal().real)
        S = S * scale * scale[:, None]
        S = np.linalg.inv((S + S.conj().T) / 2 + 1e-13 * np.eye(len(S))) * scale * scale[:, None]
        self.z = (np.vstack(waves).T @ S).astype(np.complex64)
