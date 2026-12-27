"""Exact exchange for hybrid functionals such as HSE06 and PBE0. Hartree atomic units.

    V psi_nk = - 1/volume  sum_q w_q sum_m f_m  psi_mq  v(k - q + G) * (psi_mq^* psi_nk)(G),        v(K) = 4 pi / K^2 (full + short (1 - exp(-K^2 / 4 omega^2)))

runs over all filled states m at all momenta q of the whole grid. That is a hundred times the work of everything else, so it is not done in every step.
For the states x that matter at a momentum, V x is computed once and packed into as many vectors (Lin, J. Chem. Theory Comput. 12, 2242 (2016)):

    V -> - F F^+ ,    F = V x L^-1+ ,    - x^+ V x = L L^+

which gives exactly V x for these states, and costs as little as a few more projectors. The cycle runs to its end with fixed vectors, then they are
computed anew from its states, until the energy stands still. rounds.py says how the next vectors follow from the last ones.

v is averaged over the cell of the grid around each q. The sum over the grid then approaches the integral much faster, and the point K = 0, where v can
be infinite, needs no special treatment."""

import itertools
import math

import numpy as np
from scipy.special import dawsn

from . import anywhere, levels, scf
from .crystal import good_size
from .lapack import divide_right
from .products import Grid, overlap
from .pseudo import spin_turn
from .rounds import Rounds
from .team import ALONE

FINE = 7  # odd: points along each direction of the cell over which v is averaged
COARSE = 1e-6  # Hartree: how far a cycle in a fixed exchange goes at first
SAME = 1e-7  # the largest part (squared) of a state that a symmetry of its momentum may bring out of the space of the states
EMPTY = 1e-9  # filling below which a state does not count
TASK = 8  # pairs of momenta in one piece of work
NOISE = 3e-8  # part of the exchange energy that is lost in single precision. Smaller changes mean nothing
WIDTH = 0.75  # of the Gauss functions around these points, in distances between the points. Narrower ones leave ripples in the bands
AHEAD = 3.0  # radii of that cell: farther from K = 0, the average follows from the curvature of v


def pole(square, width, spread):
    """1/K^2, averaged with a Gauss function of this width, and the derivative by K^2. square: K^2. The Gauss function is taken together with its own
    curvature, so that the average has the spread (along each direction) of a smaller region.

    The average F of 1/K^2 with the variance s = width^2 is D(x) / (x s) with Dawson's integral D and x^2 = K^2 / 2 s. To get a variance s0 to first
    order: F - (s - s0) dF/ds."""
    s = width**2
    t = np.asarray(square) / (2 * s)
    small = t < 0.05
    y = np.where(small, 1.0, t)
    x = np.sqrt(y)
    # f = D(x) / x and its derivatives by t = x^2, from D' = 1 - 2 x D
    f = dawsn(x) / x
    df = (1 - (2 * y + 1) * f) / (2 * y)
    ddf = -(2 * f + (2 * y + 3) * df) / (2 * y)
    if small.any():
        z, term, series = t[small], 1.0, []
        for n in range(1, 12):  # f = 1 - 2 t / 3 + 4 t^2 / 15 - ...
            series.append(term)
            term *= -2 / (2 * n + 1)
        series = np.polynomial.Polynomial(series)
        f[small], df[small], ddf[small] = series(z), series.deriv()(z), series.deriv(2)(z)
    more = 1 - spread / s
    return (f + more * (f + t * df)) / s, (df + more * (2 * df + t * ddf)) / (2 * s**2)


class Coulomb:
    """v(K) = 4 pi / K^2 sum_i w_i exp(-a_i K^2), averaged over the cells of a grid of momenta. parts: [(w, a)]. average: False for v itself, and for
    K = 0 its limit, or 0 if it has none."""

    def __init__(self, reciprocal, size, parts, average=True):
        self.reciprocal, self.size, self.parts, self.average = reciprocal, size, parts, average
        self.pole = sum(w for w, _ in parts)
        cell = reciprocal / np.array(size)[:, None]
        t = (np.arange(FINE) - FINE // 2) / FINE
        inside = np.stack(np.meshgrid(t, t, t, indexing='ij'), -1).reshape(-1, 1, 3)
        images = (inside + np.array(list(itertools.product((-1, 0, 1), repeat=3)))) @ cell
        far = (images**2).sum(axis=-1)
        # the cell of Wigner and Seitz has the symmetry of the grid. A point on its rim counts in equal parts on all sides
        near = far < far.min(axis=1)[:, None] + 1e-9
        self.points, self.weights = images[near], (near / near.sum(axis=1)[:, None])[near] / len(images)
        self.radius = np.sqrt((self.points**2).sum(axis=1).max())
        self.spread = np.einsum('p,pa,pb->ab', self.weights, self.points, self.points)
        # the points leave out the spread of the small parts around them, which have the shape of the whole cell. It keeps the symmetry of the grid
        self.spread = self.spread / (1 - 1 / FINE**2)
        # Around each point 1/K^2 is averaged with a Gauss function. Together they fill space evenly. Regions with sharp ends, such as balls, do not, and
        # every momentum k that lies differently between the points then gets an error of its own: that is invisible in the energies, but it ruins the
        # velocities of the electrons
        self.part = np.trace(self.spread) / FINE**2 / 3
        planes = (
            np.array([x for x in itertools.product((-1, 0, 1), repeat=3) if any(x)])
            @ np.linalg.inv(cell / FINE).T
        )
        self.width = WIDTH / np.linalg.norm(planes, axis=1).min()

    @staticmethod
    def shares(full, short, omega):
        """The parts of an interaction with a share of all of it and a share of its short range, which ends at about 1/omega."""
        return [(full + short, 0.0)] + ([(-short, 1 / (4 * omega**2))] if short else [])

    def split(self, omega):
        """(smooth, long): v as a sum of two. The first has no pole, the second is short in K: it ends at a few omega."""
        if abs(self.pole) < 1e-12:
            return self, None
        b = 1 / (4 * omega**2)
        make = lambda parts: Coulomb(self.reciprocal, self.size, parts, self.average)  # noqa: E731
        return make([*self.parts, (-self.pole, b)]), make([(self.pole, b)])

    def bare(self, square, slope=False):
        """v as a function of K^2. If averages are wanted, 1/K^2 is replaced by its average around one of the points of the cell, see pole().
        slope: also its derivative."""
        zero = square < 1e-12
        safe = np.where(zero, 1.0, square)
        if self.average and self.pole:
            inverse, change = pole(square, self.width, self.part)
        else:
            inverse = np.where(zero, 0.0, 1 / safe)
            change = -(inverse**2)
        v, dv = self.pole * inverse, self.pole * change
        for w, a in self.parts:
            if a:
                e = np.expm1(-a * safe)
                v += w * np.where(zero, -a, e / safe)
                if slope:
                    dv += w * np.where(zero, a**2 / 2, -(a * (e + 1) + e / safe) / safe)
        return (4 * np.pi * v, 4 * np.pi * dv) if slope else 4 * np.pi * v

    def __call__(self, K):
        """[...]: v at the vectors K [..., 3]."""
        square = (K**2).sum(axis=-1)
        if not self.average:
            return self.bare(square)
        out, close = np.empty(square.shape), square < ((1 + AHEAD) * self.radius) ** 2
        out[close] = self.bare(((K[close][:, None] + self.points) ** 2).sum(axis=-1)) @ self.weights
        # v(K + d) on average: v + v' <d^2> + 2 v'' <(K d)^2>, derivatives by K^2
        v, first, second = self._derivatives(square[~close], 3)
        along = ((K[~close] @ self.spread) * K[~close]).sum(axis=-1)
        out[~close] = v + first * np.trace(self.spread) + 2 * second * along
        return out

    def _derivatives(self, k2, count):
        """v without the average and its derivatives by K^2, far from the pole."""
        T = [4 * np.pi * sum(w * (-a) ** n * np.exp(-a * k2) for w, a in self.parts) for n in range(count)]
        return [
            sum(
                math.comb(n, i) * T[i] * (-1) ** (n - i) * math.factorial(n - i) / k2 ** (n - i + 1)
                for i in range(n + 1)
            )
            for n in range(count)
        ]

    def slopes(self, K):
        """v at the vectors K [n, 3] and its gradient [n, 3]."""
        if not self.average:
            v, d = self.bare((K**2).sum(axis=-1), slope=True)
            return v, 2 * d[:, None] * K
        square = (K**2).sum(axis=-1)
        close = square < ((1 + AHEAD) * self.radius) ** 2
        value, slope, spread = np.empty(len(K)), np.empty_like(K), np.trace(self.spread)
        x = K[close][:, None] + self.points
        v, d = self.bare((x**2).sum(axis=-1), slope=True)
        value[close], slope[close] = v @ self.weights, 2 * np.einsum('np,p,npa->na', d, self.weights, x)
        k = K[~close]
        v, first, second, third = self._derivatives(square[~close], 4)
        turned = k @ self.spread
        along = (turned * k).sum(axis=-1)
        value[~close] = v + first * spread + 2 * second * along
        slope[~close] = (
            2 * (first + second * spread + 2 * third * along)[:, None] * k + 4 * second[:, None] * turned
        )
        return value, slope


def whole_grid(crystal, size, k):
    """How the momenta k that symmetry has left of a grid give all others: [(momentum q, number of k, number of the rotation, 1 or -1 for time
    reversal)]."""
    size = np.array(size)
    found = {}
    for i, x in enumerate(k):
        for turn, R in enumerate(crystal.rotations):
            for s in (1, -1):
                q = s * x @ R
                whole = np.rint(q * size)
                name = tuple((whole % size).astype(int))
                if np.abs(q * size - whole).max() < 1e-6 and name not in found:
                    found[name] = (q, i, turn, s)
    if len(found) != size.prod():
        raise ValueError('The exchange needs a grid of momenta that contains zero momentum.')
    return list(found.values())


class Exchange:
    """- sum_n |n> v <n| for the filled states n of the momenta of a grid.

    share: (full, short, omega) as in Coulomb.shares(). size: the grid of the momenta, those of the states and those of the sum. each: works like map.
    reach: largest |K|^2/2 in the sum, as a multiple of the cutoff of the states. Their products contain waves up to 4, but those beyond 2 change the
    energy of MgO by 0.001 meV. Those between 1 and 2 are worth 29 meV."""

    def __init__(self, crystal, size, share, average=True, reach=2.0, each=map):
        c = self.crystal = crystal
        self.size, self.share, self.average, self.each = tuple(size), share, average, each
        self.coulomb = Coulomb(c.reciprocal, size, Coulomb.shares(*share), average)
        self.top = math.sqrt(2 * c.cutoff * reach)
        along = np.linalg.norm(c.cell, axis=1) / (2 * np.pi)
        # largest numbers of the waves of the states and of their products. Every momentum lies within half a step of zero
        self.wide = np.floor(math.sqrt(2 * c.cutoff) * along + 0.5).astype(int)
        self.box = np.floor(self.top * along + 1).astype(int)
        self.grid = tuple(good_size(int(2 * w + b) + 2) for w, b in zip(self.wide, self.box))
        self.G = np.stack(np.meshgrid(*[np.arange(-n, n + 1) for n in self.box], indexing='ij'), -1).reshape(
            -1, 3
        )
        self.q, self.states = [], []
        self.parts = 2 if c.spinor else 1
        self.mesh = Grid(self.grid, self.box, self.parts, half=c.real_matrix)

    def take(self, points, states, occupations):
        """The filled states of all momenta of the grid, from those that symmetry has left. occupations: electrons in each state."""
        self.q, self.states = [], []
        self.whole = whole_grid(self.crystal, self.size, [p.k for p in points])
        for q, i, turn, s in self.whole:
            f = np.sqrt(occupations[i] / self.crystal.holds)
            use = f > 1e-6
            home = np.rint(q)
            m, x = self._turned(points[i].m, states[i][:, use] * f[use], turn, s)
            self.q.append(q - home)
            self.states.append(((m + home).astype(int), x.astype(np.complex64)))

    def _turned(self, m, x, turn, s):
        """States x [spin and wave, state] with the plane waves m after a symmetry of the crystal, for s = -1 also after a reversal of time."""
        c, count = self.crystal, x.shape[1]
        x = scf.halves(x, len(m)) * self._phase(m, turn)
        if s < 0:
            x = x.conj()
        return s * m @ c.rotations[turn], scf.joined(self._spun(x, turn, s), count)

    def _back(self, m, x, turn, s):
        """The reverse of _turned() for states whose rows are still in the order of the first plane waves, m."""
        x = self._spun(scf.halves(x, len(m)), turn, s, back=True)
        if s < 0:
            x = x.conj()
        return scf.joined(x * self._phase(m, turn).conj(), x.shape[1] // self.parts)

    def _phase(self, m, turn):
        """What the translation that belongs to a rotation does to the plane waves m.

        In a crystal with an inversion centre at the origin the states are real, and the translation t is half a lattice vector or none, so the phase is 1 or
        -1. In a cell of several primitive ones t can also be half of a translation T = 2t of the primitive lattice. The phase is then a root of what T does
        to the wave. The root itself, taken for all waves in the same way, says nothing: T changes neither the exchange nor the space of the filled
        states. What counts is its sign."""
        turns = (m @ self.crystal.shifts[turn])[:, None]
        if not self.crystal.real_matrix:
            return np.exp(2j * np.pi * turns)
        turns = turns - np.rint(turns)
        return np.where((turns > 1e-6 - 0.25) & (turns < 1e-6 + 0.25), 1.0, -1.0)

    def _spun(self, x, turn, s, back=False):
        """The part of a symmetry that acts on the spin, for halves of states."""
        c = self.crystal
        if not c.spinor:
            return x
        U = spin_turn(c.cell.T @ c.rotations[turn] @ np.linalg.inv(c.cell.T)).conj().T
        if s < 0:  # time reversal turns the spin around as well: (up, down) -> (-down*, up*)
            U = np.array([[0, -1], [1, 0]]) @ U.conj()
        U = U.conj().T if back else U
        return np.einsum('ab,mbn->man', U, x.reshape(len(x), 2, -1, order='F')).reshape(len(x), -1, order='F')

    def inside(self, wedge, points, states):
        """The states at the images of the momenta in a reduced.Wedge: [(plane waves, states)]."""
        c, out = self.crystal, []
        for p, x in zip(points, states):
            goal = wedge(p.k)[0]
            for turn, s in itertools.product(range(len(c.rotations)), (1, -1)):
                home = goal - s * p.k @ c.rotations[turn]
                if np.abs(home - np.rint(home)).max() < 1e-6:
                    break
            m, y = self._turned(p.m, x, turn, s)
            out.append(((m - np.rint(home)).astype(int), y))
        return out

    def kernel(self, k):
        """v(k + G) / (volume times the number of momenta) for the waves of the box of the products."""
        K = (self.G + k) @ self.crystal.reciprocal
        inside = (K**2).sum(axis=-1) <= self.top**2
        v = np.zeros(len(K), np.float32)
        v[inside] = self.coulomb(K[inside]) / (self.crystal.volume * len(self.q))
        return v

    def __call__(self, k, m, x):
        """V x for states x [spin and wave, state] at the momentum k with the plane waves m."""
        mesh = self.mesh
        mine = mesh.boxed(m, x)

        def part(q, state):
            v, out, waves = self.kernel(k - q), np.zeros_like(mine), mesh.boxed(*state)
            for y, z in zip(mine, out):
                pair = mesh.values(mesh.waves(overlap(waves, y)) * v, mesh.box)
                z -= (pair[:, None] * waves).sum(axis=0)
            return out

        return mesh.unboxed(sum(self.each(part, self.q, self.states)), m)

    def everywhere(self, points, states, occupations):
        """vectors() for the states and momenta that take() has got, all at once.

        The products of the states at two momenta serve the sums at both, and symmetry gives those of all pairs that it maps onto each other. For cubic
        crystals a fifth of the pairs is left. V x = sum over the symmetries h of the momentum, h A h^-1 x / their number, where A holds one momentum of
        each set of equal ones. h^-1 x is a mixture of the states x, if all states of an energy are among them."""
        own, pairs = self._pairs(points, states)
        weights = [(f / self.crystal.holds).astype(np.float32) for f in occupations]

        def part(some):
            return self._some_pairs(points, states, weights, some)

        parts = []
        for a in range(len(points)):  # each task holds the states of one momentum in memory
            mine = [x for x in pairs if x[0] == a]
            parts += [mine[i : i + TASK] for i in range(0, len(mine), TASK)]
        A = [np.zeros((p.dimension, x.shape[1]), complex) for p, x in zip(points, states)]
        for found in self.each(part, parts):
            for a, y in found:
                A[a] += y
        out = []
        for p, x, y, turns in zip(points, states, A, own):
            y = sum(self._at_home(p, y @ E, *h) for h, E in turns) / len(turns)
            out.append(self.shaped(x, p.of_kind(y)))
        return out

    def _pairs(self, points, states):
        """([the symmetries of each momentum, see _own], [pairs of momenta (a, j, here, there)]) with the numbers a of a Momentum and j of a momentum of
        the whole grid, which is an image of another Momentum, b. here: how many momenta of the sum at a are equal to j. there: how many of the sum at
        b are equal to the image of a, or 0 if that part is in another pair."""
        size = np.array(self.size)

        def number(q):
            return np.rint(q * size).astype(int) % size @ [1, size[0], size[0] * size[1]]

        q = np.array([x[0] for x in self.whole])
        place = np.argsort(number(q))  # of a momentum in the list, from its number
        images = {
            (turn, s): place[number(s * q @ R)]
            for turn, R in enumerate(self.crystal.rotations)
            for s in (1, -1)
        }
        home = [place[number(p.k)] for p in points]
        own = [
            self._own(p, x, [h for h, to in images.items() if to[a] == a])
            for p, x, a in zip(points, states, home)
        ]
        # for each Momentum: the first of the momenta that are equal to a momentum
        first = [np.min([images[h] for h, _ in turns], axis=0) for turns in own]
        many = [np.bincount(x, minlength=len(q)) for x in first]
        done, pairs = set(), []
        for a in range(len(points)):
            for j in np.unique(first[a]):
                if (a, j) in done:
                    continue
                done.add((a, j))
                b, turn, s = self.whole[j][1:]
                back = first[b][np.flatnonzero(images[turn, s] == home[a])[0]]
                pairs.append((a, j, many[a][j], 0 if (b, back) in done else many[b][back]))
                done.add((b, back))
        return own, pairs

    def _some_pairs(self, points, states, weights, pairs):
        """What some pairs with the same a add to the sums: [(number of a Momentum, V x)]."""
        a = pairs[0][0]
        mesh = self.mesh
        mine = mesh.boxed(points[a].m, states[a])
        out, found = np.zeros_like(mine), []
        for _, j, here, there in pairs:
            q, b, turn, s = self.whole[j]
            m, x = self._turned(points[b].m, states[b], turn, s)
            m = m + np.rint(q).astype(int)
            v, back = self.kernel(points[a].k - q + np.rint(q)), []
            for w, f in zip(mesh.boxed(m, x), weights[b]):
                if f < EMPTY and not there:
                    continue
                pair = mesh.values(mesh.waves(overlap(w, mine)) * v, mesh.box)
                if f > EMPTY:
                    out -= (here * f) * (pair[:, None] * w)
                if there:
                    total = sum(g * (z.conj() * y) for g, z, y in zip(weights[a], pair, mine) if g > EMPTY)
                    back.append(-there * total)
            if there:
                y = mesh.unboxed(np.array(back), m)
                found.append((b, self._back(points[b].m, y, turn, s)))
        return [(a, mesh.unboxed(out, points[a].m)), *found]

    def _at_home(self, point, x, turn, s):
        """States after a symmetry that leaves their momentum where it is, on the plane waves of the Momentum."""
        m, y = self._turned(point.m, x, turn, s)
        m = m + np.rint(s * point.k @ self.crystal.rotations[turn] - point.k).astype(int)
        order = np.lexsort(m.T[::-1])  # as in Momentum
        return scf.joined(scf.halves(y, len(m))[order], x.shape[1])

    def torn(self, point, x):
        """The largest part (squared) of a state that a symmetry of the momentum brings out of the space of the states x."""
        c, worst = self.crystal, 0.0
        for h in itertools.product(range(len(c.rotations)), (1, -1)):
            away = h[1] * point.k @ c.rotations[h[0]] - point.k
            if np.abs(away - np.rint(away)).max() < 1e-6:
                U = x.conj().T @ self._at_home(point, x, *h)
                worst = max(worst, float(np.linalg.eigvalsh(np.eye(len(U)) - U.conj().T @ U)[-1]))
        return worst

    def _own(self, point, x, group):
        """The symmetries of a momentum, out of a group of them: [((rotation, 1 or -1 for time reversal), E)] with h^-1 x = x E. Only the first one, which
        does nothing, if there is no such E: then the last states belong to a level that is not complete."""
        out = []
        for h in group:
            U = x.conj().T @ self._at_home(point, x, *h)
            if np.abs(U.conj().T @ U - np.eye(len(U))).max() > SAME:
                return [((0, 1), np.eye(len(U)))]
            out.append((h, U.conj().T if h[1] > 0 else U.T))
        return out

    def vectors(self, point, x):
        """(F, <x|V|x>): V acts on the states x at the Momentum like - F F^+."""
        return self.shaped(x, point.of_kind(self(point.k, point.m, x)))

    @staticmethod
    def shaped(x, y):
        """(F, <x|V|x>) from states x and y = V x."""
        M = x.conj().T @ y
        M = (M + M.conj().T) / 2
        return divide_right(y, np.linalg.cholesky(-M)), M.diagonal().real

    def held(self, points, states, weights):
        """The energy of the exchange as a function of a strained crystal in which the states keep their coefficients. weights: of every state, electrons
        and momentum together. Only sums |P(G)|^2 over the products of states are needed, one for each difference of two momenta of the grid."""
        c, folds, found = self.crystal, {}, {}

        def part(point, x, w):
            use, out = w > 1e-12, []
            mine = self.mesh.boxed(point.m, x[:, use])
            for q, state in zip(self.q, self.states):
                waves = self.mesh.boxed(*state)
                S = sum(
                    a * (np.abs(self.mesh.waves(overlap(waves, y))) ** 2).sum(axis=0)
                    for a, y in zip(w[use], mine)
                )
                out.append((point.k - q, S))
            return out

        for one in self.each(part, points, states, weights):
            for k, S in one:
                name = tuple(np.round(k, 6))
                folds[name], found[name] = k, found.get(name, 0) + S

        def energy(crystal):
            v = Coulomb(crystal.reciprocal, self.size, self.coulomb.parts, self.average)
            total = 0.0
            for name, k in folds.items():
                K = self.G + k
                inside = ((K @ c.reciprocal) ** 2).sum(axis=-1) <= self.top**2  # the same waves in all cells
                total -= v(K[inside] @ crystal.reciprocal) @ found[name][inside]
            return total / (2 * crystal.volume * len(self.q))

        return energy

    def between(self, *functions, **more):
        """V between functions at any momentum, see anywhere.between()."""
        return anywhere.between(self, *functions, **more)


def ground_state_with_exchange(
    crystal,
    size,
    functional,
    *,
    tol=5e-10,
    rounds=60,
    log=None,
    tell=None,
    before=None,
    each=ALONE,
    average=True,
    **more,
):
    """As scf.ground_state, for a functional with a share of exact exchange. tell: called with a line of text after each of the outer steps.
    before: a result of this function for a similar crystal. The result also holds 'exchange', the Exchange of its states, and 'torn' if there is no gap,
    because the highest filled level is not full (without smearing only).

    The sum of the exchange always runs over the whole grid of the states. With half as many momenta along each direction it takes an eighth of the
    time, but the gap of silicon (HSE06, 6 x 6 x 6) is then 1.43 instead of 1.31 eV."""
    X = Exchange(crystal, size, functional.share, average, each=each)

    def cycle(functional, tol, before, **fixed):
        return scf.ground_state(
            crystal,
            size,
            functional=functional,
            tol=tol,
            log=log,
            before=before,
            each=each,
            twins=False,  # the exchange wants plane waves
            **fixed,
            **more,
        )

    r = None
    if before:  # its states, on the plane waves of this crystal
        k, weights = crystal.kpoints(size)
        points = scf.Points(crystal, k, twins=False)
        states = scf.carried(crystal, points, before)[3]
        if all(x is not None for x in states):
            f = before['occupations']
            if crystal.spinor and not before['crystal'].spinor:
                f = f.repeat(2, axis=1) / 2
            states = [scf.orthonormal(x[:, : f.shape[1]].astype(p.kind)) for p, x in zip(points, states)]
            r = {**before, 'points': points, 'states': states, 'weights': weights, 'occupations': f}
    if not r:
        r = cycle('PBE', max(tol, COARSE), before)
        if not more.get('smearing'):
            r = levels.whole(X, r, scf.lowest_empty)
    fock, was, past, stiff = None, 0.0, Rounds(), None
    for step in range(rounds):
        if not more.get('smearing') and levels.cut(X, r['points'], r['states']):
            return {**r, 'converged': False, 'torn': True}
        X.take(r['points'], r['states'], r['occupations'])
        found = X.everywhere(r['points'], r['states'], r['occupations'])
        weights = r['weights'][:, None] * r['occupations']
        energy = float(sum(w @ e for w, (_, e) in zip(weights, found))) / 2
        vectors, goal = [F for F, _ in found], max(tol, COARSE)
        past.add(r['states'], r['occupations'], r['weights'], vectors)
        if fock:
            # the energy of the new states in the exchange of the old ones is right to first order. This is the rest
            felt = [-(np.abs(F.conj().T @ x) ** 2).sum(axis=0) for F, x in zip(fock, r['states'])]
            rest = energy - (sum(w @ e for w, e in zip(weights, felt)) - was)
            if tell:
                tell(f'exchange {step}: energy {r["energy"] + rest:.8f} Ha, change {rest:.1e}')
            # In a mixture it can pass through zero by chance, so the size of the step counts as well, in the measure that the first round gave
            stiff = stiff or abs(rest) / past.step()
            left = max(abs(rest), stiff * past.step())
            if left < max(10 * tol, NOISE * abs(energy)) and r['converged']:
                # The bands in the exchange of their own states
                own = np.array([e - f for (_, e), f in zip(found, felt)])
                return {
                    **r,
                    'energy': r['energy'] + rest,
                    'bands': r['bands'] + own,
                    'exchange': X,
                    'fock': vectors,
                }
            # steps in a fixed exchange cost little. Going far in them keeps the bands exact, whose error is of first order in that of the density
            goal = max(tol, min(COARSE, left / 1000))
        fock, was = past.go_on(r['states'], vectors, X.shaped, goal)
        r = cycle(functional, goal, r, fock=fock, add=-was)
    X.take(r['points'], r['states'], r['occupations'])
    return {**r, 'converged': False, 'exchange': X, 'rounds': rounds}


def states_at(X, point, n, start, tol=1e-6, rounds=12, known=None):
    """The n lowest states at a momentum with the exchange of X itself, from a guess of at least n: (energies, states). The potential of the Momentum
    must have been set. known: (states, F) if the lowest of them and what the exchange does to them are known already."""
    x, old, count = start, None, 0
    if known:
        below, F = known
        felt, count = -F @ (F.conj().T @ below), below.shape[1]
        e, x, _ = scf.lowest(point, n, x, tol)
    for _ in range(rounds):
        if count:
            new = scf.outside(below, x)
            y = np.hstack([felt, point.of_kind(X(point.k, point.m, new))])
            point.feel(X.shaped(np.hstack([below, new]), y)[0])
        else:
            point.feel(X.vectors(point, x)[0])
        e, x, _ = scf.lowest(point, n, x, tol)
        if old is not None and np.abs(e - old).max() < 3 * tol:
            break
        old = e
    return e, x
