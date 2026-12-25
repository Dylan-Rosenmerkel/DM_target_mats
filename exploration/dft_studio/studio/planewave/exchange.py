"""Exact exchange for hybrid functionals such as HSE06 and PBE0. Hartree atomic units.

    V psi_nk = - 1/volume  sum_q w_q sum_m f_m  psi_mq  v(k - q + G) * (psi_mq^* psi_nk)(G),        v(K) = 4 pi / K^2 (full + short (1 - exp(-K^2 / 4 omega^2)))

runs over all filled states m at all momenta q of the whole grid. That is a hundred times the work of everything else, so it is not done in every step.
For the states x that matter at a momentum, V x is computed once and packed into as many vectors (Lin, J. Chem. Theory Comput. 12, 2242 (2016)):

    V -> - F F^+ ,    F = V x L^-1+ ,    - x^+ V x = L L^+

which gives exactly V x for these states, and costs as little as a few more projectors. The cycle runs to its end with fixed vectors, then they are
computed anew from its states, until the energy stands still.

v is averaged over the cell of the grid around each q. The sum over the grid then approaches the integral much faster, and the point K = 0, where v can
be infinite, needs no special treatment."""

import itertools
import math

import numpy as np
import scipy.fft
from scipy.spatial.transform import Rotation

from . import scf
from .crystal import good_size
from .lapack import divide_right
from .reduced import powers, terms

FINE = 7  # odd: points along each direction of the cell over which v is averaged
DEGREES, SHELLS = (
    (4, 2),
    (2.5, 6.0),
)  # of the polynomials for v beyond these multiples of the largest momentum
COARSE = 1e-6  # Hartree: how far a cycle in a fixed exchange goes at first
NOISE = 3e-8  # part of the exchange energy that is lost in single precision. Smaller changes mean nothing
SMOOTH = 0.15  # omega of what is taken out of v, as a part of the largest momentum. HSE06 has 0.18 in silicon
AHEAD = 3.0  # radii of that cell: farther from K = 0, the average follows from the curvature of v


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
        # what the points at the middle of the parts leave out of the spread of the parts themselves
        self.spread = self.spread + cell.T @ cell / (12 * FINE**2)
        self.ball = (3 * abs(np.linalg.det(cell)) / FINE**3 / (4 * np.pi)) ** (1 / 3)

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
        """v as a function of K^2. If averages are wanted, 1/K^2 is replaced by its average over a ball as large as one of the parts of the cell.
        slope: also its derivative."""
        zero = square < 1e-12
        safe = np.where(zero, 1.0, square)
        inverse = np.where(zero, 0.0, 1 / safe)
        change = -(inverse**2)
        if self.average and self.pole:
            near, R = square < (6 * self.ball) ** 2, self.ball
            change = (
                change - 2 * R**2 / 5 * inverse**3
            )  # far from the pole the average is 1/K^2 + R^2 / 5 K^4
            inverse = inverse + R**2 / 5 * inverse**2
            k = np.sqrt(np.maximum(square[near], 1e-6 * R**2))
            log = np.log((R + k) / np.maximum(abs(R - k), 1e-12))
            inverse[near] = 1.5 / R**3 * (R + (R**2 - k**2) / (2 * k) * log)
            change[near] = 1.5 / R**3 * (R / k - (R**2 + k**2) / (2 * k**2) * log) / (2 * k)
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
        k2, k = square[~close], K[~close]
        T = [sum(w * (-a) ** n * np.exp(-a * k2) for w, a in self.parts) for n in range(3)]
        first = T[1] / k2 - T[0] / k2**2
        second = T[2] / k2 - 2 * T[1] / k2**2 + 2 * T[0] / k2**3
        along = ((k @ self.spread) * k).sum(axis=-1)
        out[~close] = 4 * np.pi * (T[0] / k2 + first * np.trace(self.spread) + 2 * second * along)
        return out

    def slopes(self, K):
        """v at the vectors K [n, 3] and its gradient [n, 3]."""
        if not self.average:
            v, d = self.bare((K**2).sum(axis=-1), slope=True)
            return v, 2 * d[:, None] * K
        x = K[:, None] + self.points
        v, d = self.bare((x**2).sum(axis=-1), slope=True)
        return v @ self.weights, 2 * np.einsum('np,p,npa->na', d, self.weights, x)


def spin_turn(R):
    """What a rotation or a rotation with inversion [3, 3] (Cartesian) does to a spinor: exp(-i angle axis.sigma / 2), [2, 2]."""
    R = R * np.sign(np.linalg.det(R))
    turn = Rotation.from_matrix(R).as_rotvec()
    angle = np.linalg.norm(turn)
    x, y, z = turn / angle if angle > 1e-9 else np.zeros(3)
    sigma = np.array([[z, x - 1j * y], [x + 1j * y, -z]])
    return np.cos(angle / 2) * np.eye(2) - 1j * np.sin(angle / 2) * sigma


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
        self.turns, self.q, self.states = {}, [], []
        self.parts = 2 if c.spinor else 1

    def _turn(self, reach):
        """exp(2 pi i m x / n) along each direction for the waves -reach ... reach."""
        reach = tuple(int(x) for x in reach)
        if reach not in self.turns:
            self.turns[reach] = [
                np.exp(2j * np.pi * np.outer(np.arange(n), np.arange(-r, r + 1)) / n).astype(np.complex64)
                for n, r in zip(self.grid, reach)
            ]
        return self.turns[reach]

    def on_grid(self, x, reach):
        """sum_m x(m) exp(2 pi i m r) for functions x [function, wave], where the waves fill the box -reach ... reach: [function, x, y, z]."""
        A, B, C = self._turn(reach)
        n = len(x)
        y = x.reshape(-1, C.shape[1]) @ C.T
        y = B @ y.reshape(n, A.shape[1], B.shape[1], -1)
        return (A @ y.reshape(n, A.shape[1], -1)).reshape(n, *self.grid)

    def products(self, y):
        """The way back, to the waves of the box of the products: [function, wave]."""
        A, B, C = (x.conj().T / x.shape[0] for x in self._turn(self.box))
        n = len(y)
        y = A.astype(np.complex64) @ y.reshape(n, self.grid[0], -1)
        y = B.astype(np.complex64) @ y.reshape(n, len(A), self.grid[1], -1)
        return (y.reshape(-1, self.grid[2]) @ C.T.astype(np.complex64)).reshape(n, -1)

    def boxed(self, m, x):
        """Functions x [spin and wave, function] on the grid, [function, spin, x, y, z], in single precision."""
        x = scf.halves(x, len(m))
        reach = np.abs(m).max(axis=0)
        step = np.array([(2 * reach[1] + 1) * (2 * reach[2] + 1), 2 * reach[2] + 1, 1])
        out = np.zeros((x.shape[1], np.prod(2 * reach + 1)), np.complex64)
        out[:, (m + reach) @ step] = x.T
        return self.on_grid(out, reach).reshape(-1, self.parts, *self.grid)

    def take(self, points, states, occupations):
        """The filled states of all momenta of the grid, from those that symmetry has left. occupations: electrons in each state."""
        self.q, self.states = [], []
        for q, i, turn, s in whole_grid(self.crystal, self.size, [p.k for p in points]):
            f = np.sqrt(occupations[i] / self.crystal.holds)
            use = f > 1e-6
            home = np.rint(q)
            m, x = self._turned(points[i].m, states[i][:, use] * f[use], turn, s)
            self.q.append(q - home)
            self.states.append(((m + home).astype(int), x.astype(np.complex64)))

    def _turned(self, m, x, turn, s):
        """States x [spin and wave, state] with the plane waves m after a symmetry of the crystal, for s = -1 also after a reversal of time."""
        c, count = self.crystal, x.shape[1]
        x = scf.halves(x, len(m)) * np.exp(2j * np.pi * m @ c.shifts[turn])[:, None]
        m = s * m @ c.rotations[turn]
        if s < 0:
            x = x.conj()
        if c.spinor:
            U = spin_turn(c.cell.T @ c.rotations[turn] @ np.linalg.inv(c.cell.T)).conj().T
            if s < 0:  # time reversal turns the spin around as well: (up, down) -> (-down*, up*)
                U = np.array([[0, -1], [1, 0]]) @ U.conj()
            x = x.reshape(len(m), 2, -1, order='F')
            x = np.einsum('ab,mbn->man', U, x).reshape(len(m), -1, order='F')
        return m, scf.joined(x, count)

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
            if c.real_matrix:  # then all coefficients have one phase
                y = y * np.exp(-2j * np.pi * s * p.m[0] @ c.shifts[turn])
                y = y.real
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
        mine = self.boxed(m, x)

        def part(q, state):
            v, out, waves = self.kernel(k - q), np.zeros_like(mine), self.boxed(*state)
            for y, z in zip(mine, out):
                pair = self.on_grid(self.products((waves.conj() * y).sum(axis=1)) * v, self.box)
                z -= (pair[:, None] * waves).sum(axis=0)
            return out

        total = sum(self.each(part, self.q, self.states))
        total = scipy.fft.fftn(total, axes=(2, 3, 4), norm='forward', overwrite_x=True)
        return scf.joined(total[(..., *(m % self.grid).T)].reshape(-1, len(m)).T, x.shape[1])

    def vectors(self, point, x):
        """(F, <x|V|x>): V acts on the states x at the Momentum like - F F^+."""
        y = self(point.k, point.m, x)
        y = y.real if point.kind.kind == 'f' else y
        y = y.astype(point.kind)
        M = x.conj().T @ y
        M = (M + M.conj().T) / 2
        return divide_right(y, np.linalg.cholesky(-M)), M.diagonal().real

    def held(self, points, states, weights):
        """The energy of the exchange as a function of a strained crystal in which the states keep their coefficients. weights: of every state, electrons
        and momentum together. Only sums |P(G)|^2 over the products of states are needed, one for each difference of two momenta of the grid."""
        c, folds, found = self.crystal, {}, {}

        def part(point, x, w):
            use, out = w > 1e-12, []
            mine = self.boxed(point.m, x[:, use])
            for q, state in zip(self.q, self.states):
                waves = self.boxed(*state).conj()
                S = sum(
                    a * (np.abs(self.products((waves * y).sum(axis=1))) ** 2).sum(axis=0)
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

    def between(self, basis, m, k, radius, degree, test=()):
        """V in a basis of functions [spin and wave, function], at any momentum: (matrices M, Long or None, exact matrices at the momenta `test`), with
        V(k) = sum_p x_p(k) M_p + Long(k), x being reduced.powers(k / radius).

        <i|V(k)|j> = - sum v(k - q + G) P_i^*(G) P_j(G) with products P of a function and a filled state that do not depend on k. Each v is fitted
        by a polynomial in k, of high degree close to K = 0 and of a low one far from it, which needs one pass over all products for all momenta.
        The peak that v has at K = 0 without a screening is too sharp for that. It is taken out, and the few products under it are kept (Long).
        k: momenta to fit to (Cartesian), several more than there are terms."""
        c, count = self.crystal, basis.shape[1]
        functions = self.boxed(m, basis)
        rows = [len(terms(d)) for d in (degree, *DEGREES)]
        some = [min(len(k), 2 * n + 10) for n in rows]
        fits = [
            np.linalg.pinv(powers(k[:n] / radius, d)[0], rcond=1e-12)
            for n, d in zip(some, (degree, *DEGREES))
        ]
        ends = [0.0, *(x * radius for x in SHELLS), np.inf]
        smooth, peak = self.coulomb.split(SMOOTH * radius)
        wide = 7 * SMOOTH * radius + self.coulomb.radius  # there the peak has come down to exp(-12)
        places = [_places(degree, d) for d in (degree, *DEGREES)]
        reals = c.real_matrix
        kind = np.dtype(np.float32 if reals else np.complex64)

        def gram(P, x=None):
            """sum_G P_i^* x P_j over the plane waves G [function, plane wave]; only its real part if that is all there is."""
            if reals:
                P = P.view(np.float32)
                return (P if x is None else P * np.repeat(x, 2)) @ P.T
            return (P if x is None else P * x).conj() @ P.T

        def part(q, state):
            K = (self.G - q) @ c.reciprocal
            size = np.linalg.norm(K, axis=1)
            out = np.zeros((rows[0] + len(test), count, count), kind)
            shells = []
            for a, b, n, fit in zip(ends, ends[1:], some, fits):
                here = np.flatnonzero((size >= a) & (size < min(b, self.top)))
                v = [smooth(K[here] + x) for x in k[:n]] + [self.coulomb(K[here] + x) for x in test]
                v = np.array(v) / (c.volume * len(self.q))
                shells.append((here, np.concatenate([fit @ v[:n], v[n:]]).astype(np.float32)))
            close, under = [], []
            if peak:
                mine = np.flatnonzero(size < wide + radius)
                mine = mine[(np.linalg.norm(K[mine][:, None] + k, axis=2) < wide).any(axis=1)]
            for w in self.boxed(*state):
                pair = self.products((w.conj() * functions).sum(axis=1))
                close.append(pair.take(shells[0][0], axis=1))
                if peak:
                    under.append(pair.take(mine, axis=1))
                for (here, v), to in zip(shells[1:], places[1:]):
                    P = pair.take(here, axis=1)
                    for i, x in zip((*to, *range(rows[0], len(out))), v):
                        out[i] -= gram(P, x)
            P = np.array(close).transpose(2, 1, 0)  # [plane wave, function, state]
            M = np.array([gram(np.ascontiguousarray(x)) for x in P]).reshape(len(P), -1)
            out -= (shells[0][1] @ M.view(np.float32)).view(kind).reshape(out.shape)
            return out, (K[mine], np.array(under).transpose(2, 0, 1)) if peak else None

        total, long = 0, []
        for x, under in self.each(part, self.q, self.states):
            total = total + x.astype(float if reals else complex)
            long.append(under)
        total = (total + total.conj().transpose(0, 2, 1)) / 2
        return total[: rows[0]], self._long(peak, wide, long, reals), total[rows[0] :]

    def _long(self, peak, wide, found, reals):
        """The products under the peak of v, from all momenta q."""
        if not peak:
            return None
        most = max(P.shape[1] for _, P in found)  # filled states; in a metal some momenta have fewer
        P = np.concatenate([np.pad(P, ((0, 0), (0, most - P.shape[1]), (0, 0))) for _, P in found])
        P = P / np.sqrt(self.crystal.volume * len(self.q))
        if reals:
            P = np.concatenate([P.real, P.imag], axis=1)
        return Long(peak, wide, np.concatenate([K for K, _ in found]), P)


class Long:
    """The part of the exchange that comes from the peak of v at K = 0, in a basis of functions: - sum v(k + K) P^+ P. K: q and G together, [n, 3].
    P: products of the filled states and the functions [n, state, function]."""

    def __init__(self, v, reach, K, P):
        self.v, self.reach, self.K, self.P = v, reach, K, P.astype(complex if np.iscomplexobj(P) else float)

    def _near(self, k):
        K = self.K + k
        use = (K**2).sum(axis=1) < self.reach**2
        return K[use], self.P[use]

    def matrix(self, k):
        """[function, function] at the momentum k (Cartesian)."""
        K, P = self._near(k)
        P = (P * np.sqrt(np.maximum(self.v(K), 0))[:, None, None]).reshape(-1, P.shape[2])
        return -P.conj().T @ P

    def slopes(self, k, y):
        """d<y|V|y>/dk [state, direction] for states y [function, state] in the basis."""
        K, P = self._near(k)
        return -np.einsum('nsy,na->ya', np.abs(P @ y) ** 2, self.v.slopes(K)[1])


def _places(degree, low):
    """Where the terms of powers(., low) stand in powers(., degree)."""
    where = {x: i for i, x in enumerate(terms(degree))}
    return [where[x] for x in terms(low)]


def ground_state_with_exchange(
    crystal,
    size,
    functional,
    tol=5e-10,
    rounds=20,
    log=None,
    tell=None,
    before=None,
    each=map,
    average=True,
    **more,
):
    """As scf.ground_state, for a functional with a share of exact exchange. tell: called with a line of text after each of the outer steps.
    before: a result of this function for a similar crystal. The result also holds 'exchange', the Exchange of its states.

    The sum of the exchange always runs over the whole grid of the states. With half as many momenta along each direction it takes an eighth of the
    time, but the gap of silicon (HSE06, 6 x 6 x 6) is then 1.43 instead of 1.31 eV."""
    X = Exchange(crystal, size, functional.share, average, each=each)

    def cycle(functional, tol, before, **fixed):
        return scf.ground_state(
            crystal, size, functional=functional, tol=tol, log=log, before=before, each=each, **fixed, **more
        )

    r = None
    if before:  # its states, on the plane waves of this crystal
        k, weights = crystal.kpoints(size)
        points = [scf.Momentum(crystal, x) for x in k]
        states = scf.carried(crystal, points, before)[2]
        if all(x is not None for x in states):
            f = before['occupations']
            if crystal.spinor and not before['crystal'].spinor:
                f = f.repeat(2, axis=1) / 2
            states = [scf.orthonormal(x[:, : f.shape[1]].astype(p.kind)) for p, x in zip(points, states)]
            r = {**before, 'points': points, 'states': states, 'weights': weights, 'occupations': f}
    r = r or cycle('PBE', max(tol, COARSE), before)
    fock, was = None, 0.0
    for step in range(rounds):
        X.take(r['points'], r['states'], r['occupations'])
        found = [X.vectors(p, x) for p, x in zip(r['points'], r['states'])]
        weights = r['weights'][:, None] * r['occupations']
        energy = float(sum(w @ e for w, (_, e) in zip(weights, found))) / 2
        goal = max(tol, COARSE)
        if fock:
            # the energy of the new states in the exchange of the old ones is right to first order. This is the rest
            felt = [-(np.abs(F.conj().T @ x) ** 2).sum(axis=0) for F, x in zip(fock, r['states'])]
            rest = energy - (sum(w @ e for w, e in zip(weights, felt)) - was)
            if tell:
                tell(f'exchange {step}: energy {r["energy"] + rest:.8f} Ha, change {rest:.1e}')
            if abs(rest) < max(10 * tol, NOISE * abs(energy)) and r['converged']:
                own = np.array(
                    [e - f for (_, e), f in zip(found, felt)]
                )  # the bands in the exchange of their own states
                return {**r, 'energy': r['energy'] + rest, 'bands': r['bands'] + own, 'exchange': X}
            # steps in a fixed exchange cost little. Going far in them keeps the bands exact, whose error is of first order in that of the density
            goal = max(tol, min(COARSE, abs(rest) / 1000))
        fock, was = [F for F, _ in found], energy
        r = cycle(functional, goal, r, fock=fock, add=-was)
    X.take(r['points'], r['states'], r['occupations'])
    return {**r, 'converged': False, 'exchange': X}


def states_at(X, point, n, start, tol=1e-6, rounds=12):
    """The n lowest states at a momentum with the exchange of X itself, from a guess of at least n: (energies, states). The potential of the Momentum
    must have been set."""
    x, old = start, None
    for _ in range(rounds):
        point.feel(X.vectors(point, x)[0])
        e, x, _ = scf.lowest(point, n, x, tol)
        if old is not None and np.abs(e - old).max() < 3 * tol:
            break
        old = e
    return e, x
