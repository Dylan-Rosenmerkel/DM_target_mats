"""The bands of a whole Brillouin zone as small matrices around some of its momenta, with their Berry curvature and their spin.

Around a momentum k the states close to the gap are coupled to each other exactly and to all others in second order (Loewdin), as in flow.py:

    H(q) = E + q.A + qq:B / 2.

The states of a reduced basis have functions that do not depend on the momentum, so the curvature of a band is a sum over the other states,

    W_n = curl i <n | d/dk n> = -2 Im sum_m <n| v_a |m> <m| v_b |n> / (E_n - E_m)^2,    v = dH/dk.

Here its part from the near states m comes from H(q), and the far ones leave the matrix

    O_ab = i (X_a^+ X_b - X_b^+ X_a),    X_a = <far| v_a |near> / (E_near - E_far),

which acts like a magnetic field in the space of the near states: they get the connection q x O / 2 as well. For the curvature of all filled bands together only
pairs of a filled and an empty state count, so the far states above and below are kept apart.

studio/curvature.py asks for the numbers when somebody looks at a run. The file with the matrices is enough for that. Atomic units here; a momentum is a
point in fractions of the reciprocal vectors, a step q from it is Cartesian."""

from typing import NamedTuple

import numpy as np
from scipy.ndimage import maximum_filter1d
from scipy.special import dawsn

from .crystal import BOHR, HARTREE
from .flow import PAIRS as SECONDS
from .flow import Zone, dagger
from .reduced import AXIS

CURLS = ((1, 2), (2, 0), (0, 1))  # the two directions whose curl points along x, y, z
STEP = 1e-3  # of the radius of the zone: for second derivatives, from the exact slopes on both sides
# The near states end at the widest gap between levels that lies this far from the wanted energies
CLOSE, FAR = 9 / HARTREE, 14 / HARTREE
WINDOW = 1.0  # eV on both sides of the gap or the Fermi level, for the current of the spin
SAME = 1e-5 / HARTREE  # states closer than this count as one level
THIN = 1e-9  # Hartree: the least range of energies in a cell of the mesh
TOGETHER = 64  # momenta that are solved in one go
NEARBY = 5  # levels: how far around the largest uncertainty counts
SIEMENS = 2.434134e-4  # e^2 / hbar


class Patch(NamedTuple):
    """The states near one momentum. Matrices are [..., near state, near state], directions come first."""

    first: int  # number of states below the near ones
    e: np.ndarray
    A: np.ndarray  # slopes of H [3]
    B: np.ndarray  # its second derivatives [6], in the order of flow.PAIRS
    up: np.ndarray  # O of the states above the near ones [3], for the curls along x, y, z
    down: np.ndarray  # and of those below
    rest: np.ndarray  # [3] curvature of the states below that comes from those above
    S: np.ndarray  # spin [3], or [0] without spin-orbit coupling
    dS: np.ndarray  # and how it changes with the momentum [3, 3]: slope, component

    def solve(self, q):
        """At the steps q: energies [q, state], states [q, state, state], dH/dk and the connection [q, 3, state, state]."""
        n = len(self.e)
        twice = np.empty((3, 3, n, n), self.B.dtype)
        for (a, b), x in zip(SECONDS, self.B):
            twice[a, b] = twice[b, a] = x
        bend = np.tensordot(q, twice, axes=(1, 0))
        H = np.tensordot(q, self.A, axes=(1, 0)) + (bend * q[:, :, None, None]).sum(axis=1) / 2
        H[:, range(n), range(n)] += self.e
        e, U = np.linalg.eigh(H)
        O = self.up + self.down
        x, y, z = (q[:, i, None, None] for i in range(3))
        flow = np.stack([z * O[1] - y * O[2], x * O[2] - z * O[0], y * O[0] - x * O[1]], axis=1) / 2
        return e, U, self.A + bend, flow


def _between(U, x, w):
    """U^+ x w for matrices x [(q,) direction, state, state] and columns w of U."""
    return dagger(U)[:, None] @ (x @ w[:, None])


def _own(x, w):
    """The diagonal of w^+ x w, [q, direction, column]."""
    return (w.conj()[:, None] * (x @ w[:, None])).sum(axis=2).real


def bands(p, q, filled=None, want=('v', 'W', 's'), show=slice(None)):
    """What the bands do at the steps q from the momentum of the patch p: a dictionary of arrays with the energies e [q, band] and those of these names

    v [q, band, 3]: slope. W [q, band, 3]: curvature. s [q, band, 3]: spin, from -1 to 1. sea [q, 3]: curvature of all filled states. p [q, empty, filled, 3, 3]:
    v_a v_b* of the elements of dH/dk that lift an electron, for light with any polarisation.

    filled: number of filled bands in the crystal, or a Fermi energy as a float. show: which of the near states count as bands."""
    e, U, slope, flow = p.solve(q)
    out, n = {'e': e[:, show]}, len(p.e)
    if 's' in want:
        out['s'] = _own(p.S + np.tensordot(q, p.dS, axes=(1, 0)), U[:, :, show]).swapaxes(1, 2)
    if not {*want} - {'s'}:
        return out
    use = slice(None) if {'sea', 'p'} & {*want} else show
    w = U[:, :, use]
    dH, A = _between(U, slope, w), _between(U, flow, w)
    here = range(*use.indices(n))
    if 'v' in want:
        v = dH[:, :, here, range(len(here))].real.swapaxes(1, 2)
        out['v'] = v if use == show else v[:, show]
    gap = e[:, None, use] - e[:, :, None]  # E_n - E_m at [any state m, band n]
    apart = np.abs(gap) > SAME
    D = dH * np.where(apart, 1 / np.where(apart, gap, 1), 0)[:, None]
    if 'W' in want:
        W = _loop(D, A) + _own(p.up + p.down, w)
        out['W'] = (W if use == show else W[:, :, show]).swapaxes(1, 2)
    if 'sea' in want:
        f = (
            e < filled
            if isinstance(filled, float)
            else np.broadcast_to(np.arange(n) + p.first < filled, e.shape)
        )
        across = (~f[:, :, None] & f[:, None, :])[:, None]
        down = np.trace(p.down, axis1=1, axis2=2).real
        out['sea'] = (
            ((_loop(D * across, A) + _own(p.up + p.down, w)) * f[:, None]).sum(axis=2) + p.rest - down
        )
    if 'p' in want:
        v = dH - 1j * gap[:, None] * A
        up, low = slice(filled - p.first, show.stop), slice(show.start, filled - p.first)
        out['p'] = np.einsum('qaul,qbul->qulab', v[:, :, up, low], v[:, :, up, low].conj())
    return out


def _loop(D, A):
    """What the near states add to the curvature of each other [q, 3, column]. D: slopes over differences of energy, A: connection, both between any
    state (row) and the bands (column)."""
    c = D.conj()
    return np.stack(
        [
            (2 * (c[:, a] * A[:, b] - c[:, b] * A[:, a]).real - 2 * (c[:, a] * D[:, b]).imag).sum(axis=1)
            for a, b in CURLS
        ],
        axis=1,
    )


# ---------------------------------------------------------------- from a reduced basis
def cuts(e, low, high):
    """The near states e[first:last] of a momentum. They end on either side at the widest gap between two levels that reaches into the energies from CLOSE to
    FAR beyond low and high, so that no level of several states is cut."""
    wide = np.diff(e)

    def widest(use, other):
        i = np.flatnonzero(use)
        return int(i[np.argmax(wide[i])]) + 1 if len(i) else other

    first = widest((e[:-1] < low - CLOSE) & (e[1:] > low - FAR), 0)
    return first, widest((e[1:] > high + CLOSE) & (e[:-1] < high + FAR), len(e))


def spins(basis):
    """The matrices of the spin between the functions of a reduced.Reduced, along x, y and z; none without spin-orbit coupling."""
    x = basis.basis
    if not basis.crystal.spinor:
        return np.zeros((0, x.shape[1], x.shape[1]), complex)
    up, down = np.split(x, 2)
    flip = up.conj().T @ down
    return np.array(
        [flip + dagger(flip), -1j * (flip - dagger(flip)), up.conj().T @ up - down.conj().T @ down]
    )


def _curl(X):
    return np.array([1j * (dagger(X[a]) @ X[b] - dagger(X[b]) @ X[a]) for a, b in CURLS])


class Centre:
    """One momentum k (Cartesian) of the basis, whose near states reach beyond the energies low to high. S: spins() of the basis."""

    def __init__(self, basis, S, k, low, high):
        H, self.push = next(basis.at(k[None], True))
        e, y = np.linalg.eigh(H)
        first, last = cuts(e, low, high)
        self.S, self.first, self.w, self.e = S, first, y[:, first:last], e[first:last]
        self.far = np.r_[0:first, last : len(e)]
        self.below, self.above, self.lowest, self.highest = y[:, :first], y[:, last:], e[:first], e[last:]
        self.y = y
        self.slopes = np.array(self.push(self.w))  # [direction, function, near state]
        self.v = dagger(y) @ self.slopes
        self.over = 1 / (self.e - e[self.far][:, None])
        h = STEP * basis.radius
        beside = np.array([push(self.w) for _, push in basis.at(k + h * np.r_[np.eye(3), -np.eye(3)], True)])
        # of the slopes [derivative, direction, function, near state]
        self.change = (beside[:3] - beside[3:]) / (2 * h)

    def patch(self):
        near = slice(self.first, self.first + len(self.e))
        A, X = self.v[:, self.far], self.v[:, self.far] * self.over
        B = dagger(self.w) @ self.change
        seconds = []
        for a, b in SECONDS:
            x = (B[a, b] + B[b, a]) / 2 + dagger(A[a]) @ X[b] + dagger(X[a]) @ A[b]
            seconds.append((x + dagger(x)) / 2)
        S = dagger(self.y) @ self.S @ self.w
        mixed = dagger(X)[:, None] @ S[:, self.far]
        up, down = _curl(X[:, self.first :]), _curl(X[:, : self.first])
        rest = [
            -2 * (x.conj() * y).imag.sum()
            for x, y in (self._across(self.push(self.below))[[a, b]] for a, b in CURLS)
        ]
        return Patch(
            self.first,
            self.e,
            self.v[:, near],
            np.array(seconds),
            up,
            down,
            np.array(rest),
            S[:, near],
            mixed + dagger(mixed),
        )

    def _across(self, x):
        """<above| x / (E_below - E_above) for something done to the states below [..., function, state]."""
        return (self.above.conj().T @ np.array(x)) / (self.lowest - self.highest[:, None])

    def current(self, share):
        """What the current of the spin needs, see Current. share: from tensor()."""
        turned = self.S @ self.w  # [component, function, near state]
        moved = np.array([self.push(x) for x in turned])
        # {spin, velocity} / 2 [component, direction, any state, near state]
        j = dagger(self.y) @ (self.S[:, None] @ self.slopes + moved) / 2
        X, J = self.v[:, self.far] * self.over, _shared(share, j)
        near, Y = J[:, :, self.first : self.first + len(self.e)], J[:, :, self.far] * self.over
        change = _shared(share, (dagger(turned)[:, None, None] @ self.change).swapaxes(1, 2))
        change = change / 2 + dagger(X)[None, None] @ J[:, :, None, self.far]
        up, down = (
            1j * (dagger(Y[:, :, x]) @ X[:, x]).sum(axis=1)
            for x in (slice(self.first, None), slice(self.first))
        )
        up, down = up + dagger(up), down + dagger(down)
        rest = np.zeros(len(share))
        if self.first:
            slopes = np.array(self.push(self.below))
            turned = self.S @ self.below
            moved = np.array([self.push(x) for x in turned])
            j = _shared(share, self._across((self.S[:, None] @ slopes + moved) / 2))
            rest = -2 * (j.conj() * self._across(slopes)).imag.sum(axis=(1, 2, 3))
        return Current(near, change + dagger(change), up + down, rest - np.trace(down, axis1=1, axis2=2).real)


# ---------------------------------------------------------------- the current of the spin
class Current(NamedTuple):
    """What a Patch does not hold for the current of the spin across a field. The first index is a part of the tensor, see tensor()."""

    j: np.ndarray  # {spin, velocity} / 2 [part, direction of the field, near state, near state]
    dj: np.ndarray  # its slopes [part, direction of the field, slope, near state, near state]
    K: np.ndarray  # from the far states [part, near state, near state]
    rest: np.ndarray  # [part] from the states below the near ones, which are filled, and all others

    def at(self, p, q, edges):
        """Energies [q, state], what every state adds [q, part, state], and how much its energy changes along the edges of a cell of the mesh [edge, q, state].
        edges: of that cell, 1/bohr. What a state adds is an average over the cell, in which the distances of the bands change as well."""
        e, U, slope, flow = p.solve(q)
        dH, A = _between(U, slope, U), _between(U, flow, U)
        gap = e[:, None, :] - e[:, :, None]
        change = np.einsum('ed,qdnn->eqn', edges, dH).real
        spread = ((change[:, :, None, :] - change[:, :, :, None]) ** 2).sum(axis=0) / 12
        v = (dH - 1j * gap[:, None] * A) * inverse_square(gap, spread)[:, None]
        out = _own(self.K, U)
        for i, (j, dj) in enumerate(zip(self.j, self.dj)):
            j = _between(U, j + np.einsum('qd,bdmn->qbmn', q, dj), U)
            out[:, i] -= 2 * (j.conj() * v).imag.sum(axis=(1, 2))
        return e, out, change


def inverse_square(gap, spread):
    """1 / gap^2, or 0 for states of one level, where the gap is spread around its value with this variance.

    Where two bands cross, one point of a mesh can lie so close to the crossing that 1 / gap^2 there is a thousand times its average over the cell of that point.
    Of the two states only what is filled of one and not of the other counts, and that is proportional to the gap. So this is the average of 1 / gap, divided by
    the gap: for a normal distribution Dawson's function."""
    apart = np.abs(gap) > SAME
    gap, wide = np.where(apart, gap, 1), np.sqrt(2 * spread + THIN**2)
    return np.where(apart, 2 * dawsn(gap / wide) / (wide * gap), 0)


def _shared(share, j):
    """[part, direction of the field, ...] from [component of the spin, direction of the current, ...]."""
    return np.tensordot(share, j, axes=((1, 2), (0, 1)))


def tensor(turns):
    """The current of the spin along x, y, z that flows along y, z, x in a field along z, x, y, averaged over a crystal's symmetries (Cartesian matrices).

    (share [part, spin, current, field], which part each of the three is): the average is a sum of all 27 components of the tensor with these weights, and
    in a crystal of high symmetry the three are the same."""
    parts = []
    for c in range(3):
        a, b = CURLS[c]
        parts.append(
            sum(np.linalg.det(R) * np.einsum('i,j,k->ijk', R[c], R[a], R[b]) for R in turns) / len(turns)
        )
    parts = np.round(np.array(parts), 12) + 0.0
    share, which = np.unique(parts, axis=0, return_inverse=True)
    return share, which.ravel()


class Levels(NamedTuple):
    """The energies up to which states are filled. edges: top of the filled and bottom of the empty bands, None for a metal; filled: number of bands."""

    e: np.ndarray
    filled: int
    edges: tuple | None = None

    def below(self, e, width, first):
        """How much of a cell of the mesh lies below each energy [level, q, state], if the energies in it are spread evenly over e -+ width. Bands that meet
        in the cell share the largest width: two states of nearly one energy add huge and opposite numbers, which must cancel."""
        meet = np.abs(e[:, :, None] - e[:, None, :]) <= width[:, None, :]
        width = np.where(meet, width[:, None, :], width[:, :, None]).max(axis=2)
        low, high = e - width, e + width
        if self.edges is not None:  # nothing lies in the gap
            full = np.arange(e.shape[1]) + first < self.filled
            high = np.where(full, np.minimum(high, self.edges[0]), high)
            low = np.where(full, np.minimum(low, self.edges[0] - THIN), np.maximum(low, self.edges[1]))
        high = np.maximum(high, low + THIN)
        return np.clip((self.e[:, None, None] - low) / (high - low), 0, 1)


class Mesh(NamedTuple):
    """The points of a mesh around any momentum of the patches, up to half the way to the next one."""

    size: np.ndarray  # points along the three directions of the zone
    places: np.ndarray  # steps from the momentum, in whole numbers of steps of the mesh
    weights: np.ndarray
    edges: np.ndarray  # of one of its cells [edge, 3], 1/bohr

    @classmethod
    def around(cls, zone, finer):
        """finer: how many points there are along each direction for one momentum of the patches."""
        size, (steps, weights) = zone.grid * finer, zone.stencil(finer, zone.grid)
        edges = zone.reciprocal[zone.free] / size[zone.free, None]
        return cls(size, np.rint(steps * size).astype(int), weights, edges)


class Sweep:
    """Adds up the current of the spin over the zone, on a mesh `finer` times as dense as the momenta of the patches, an even number, and on one with half as
    many points along each direction."""

    def __init__(self, zone, turns, levels, volume, finer):
        self.zone, self.levels, self.volume = zone, levels, volume
        self.share, self.which = tensor(turns)
        self.meshes = [Mesh.around(zone, n) for n in (finer, finer // 2)]

    def steps_from(self, k, mesh):
        """The steps (Cartesian) from the momentum k (fractions) to the points of the mesh, and their weights. Those that symmetry turns into each other
        become one: the one that stays in the wedge of the zone."""
        images = np.array([mesh.places @ u.T for u in self.zone.keep(k)])
        steps = images / mesh.size @ self.zone.reciprocal
        best = inside((k @ self.zone.reciprocal)[None], steps, True)
        places, back = np.unique(images[best, np.arange(len(best))], axis=0, return_inverse=True)
        return places / mesh.size @ self.zone.reciprocal, np.bincount(back.ravel(), mesh.weights)

    def around(self, centre, patch, k, share):
        """What the surroundings of the momentum k add: [mesh, level, part], and the weights [mesh]. share: of the zone that k stands for."""
        current = centre.current(self.share)
        out, total = np.zeros((len(self.meshes), len(self.levels.e), len(self.share))), []
        for mesh, found in zip(self.meshes, out):
            q, weights = self.steps_from(k, mesh)
            for i in range(0, len(q), TOGETHER):
                use = slice(i, i + TOGETHER)
                e, value, change = current.at(patch, q[use], mesh.edges)
                full = self.levels.below(e, np.abs(change).sum(axis=0) / 2, patch.first)
                found += np.einsum('q,lqn,qtn->lt', weights[use], full, value, optimize=True)
            found += weights.sum() * current.rest
            total.append(weights.sum())
        return share * out, share * np.array(total)

    def result(self, found):
        """(conductivity [level, 3] in (hbar / e) S/cm, its uncertainty). The error of a mesh is proportional to the square of its step, so that what the finer one
        still misses is a third of the difference of the two; the largest one nearby, since the difference changes its sign now and then."""
        sums, weights = (sum(x[i] for x in found) for i in (0, 1))
        # plus: the field pushes an electron with -e, and platinum gets a positive number, as everywhere in the literature
        scale = SIEMENS * 1e8 / (2 * self.volume * BOHR)
        fine, coarse = scale * sums / weights[:, None, None]
        error = maximum_filter1d(np.abs(fine - coarse) / 3, NEARBY, axis=0)
        return fine[:, self.which], error[:, self.which]


# ---------------------------------------------------------------- the whole zone
class Patches:
    """The bands of a crystal at any momentum, from the patch that is closest to it or to an image of it under a symmetry.

    grid: the mesh of momenta with patches; start [n, 3]: those that symmetry leaves (fractions); turns [m, 3, 3]: the symmetries k -> k @ turn, and signs [m]:
    -1 for those that run time backwards. level: how many bands the electrons fill, not a whole number in some metals. flat: the direction across a single
    layer. each: works like map.

    Like curvature.Bloch it speaks of the bands that all patches have in common, n of them from number `first` of the crystal on, in eV and Angstrom."""

    def __init__(self, reciprocal, grid, start, turns, signs, *, level, flat, patches, each=map):
        self.reciprocal, self.grid, self.flat, self.each = np.array(reciprocal), np.array(grid), flat, each
        self.level = float(level)
        self.start, self.turns, self.signs, self.patches = (
            np.array(start),
            np.array(turns),
            np.array(signs),
            list(patches),
        )
        self.cell = 2 * np.pi * np.linalg.inv(self.reciprocal).T * BOHR
        self.first = max(p.first for p in self.patches)
        self.n = min(p.first + len(p.e) for p in self.patches) - self.first
        self.S = True if len(self.patches[0].S) else None
        self.home, self.leads = self._homes()
        back = np.linalg.inv(self.reciprocal)
        self.turned = back @ self.turns @ self.reciprocal  # for Cartesian rows
        self.axial = self.signs * np.linalg.det(self.turned).round()

    def _homes(self):
        """For every point of the mesh the patch that speaks for it, and which symmetries lead there [symmetry, point]."""
        points = np.stack(np.meshgrid(*[np.arange(n) for n in self.grid], indexing='ij'), axis=-1).reshape(
            -1, 3
        )
        number = np.full(len(points), -1)
        number[self._place(np.rint(self.start * self.grid).astype(int))] = np.arange(len(self.start))
        there = []
        for turn in self.turns:
            x = points / self.grid @ turn * self.grid
            whole = np.abs(x - np.rint(x)).max(axis=1) < 1e-6
            there.append(np.where(whole, number[self._place(np.rint(x).astype(int))], -1))
        home = np.max(there, axis=0)
        if (home < 0).any():
            raise ValueError('a momentum of the mesh without a patch')
        return home, np.array(there) == home

    def _place(self, x):
        return np.ravel_multi_index((x % self.grid).T, self.grid)

    def _closest(self, k):
        """For momenta k (fractions): the number of the patch, of the symmetry that leads to it, and the Cartesian step from its centre. Of several such
        symmetries the one that leads into the wedge of the zone, where the reduced basis is best."""
        k = np.array(k, float)
        if self.flat is not None:
            k[:, self.flat] = 0
        points = np.rint(k * self.grid).astype(int)
        ways = [(0,) if n == 1 else (-1, 0, 1) for n in self.grid]
        points = points[:, None] + np.stack(np.meshgrid(*ways, indexing='ij'), axis=-1).reshape(-1, 3)
        steps = (k[:, None] - points / self.grid) @ self.reciprocal
        best = (steps**2).sum(axis=2).round(12).argmin(axis=1)
        rows = np.arange(len(k))
        place = self._place(points[rows, best])
        images = steps[rows, best] @ self.turned
        way = inside(self.start[self.home[place]] @ self.reciprocal, images, self.leads[:, place])
        return self.home[place], way, images[way, rows]

    def energies(self, k):
        """[k, band] (eV) at momenta in fractions of the reciprocal vectors."""
        return self.states(k, only=())['e']

    def states(self, k, filled=None, more=(), only=None):
        """The same as curvature.Bloch.states(), without 'J'. filled counts the bands from the first one here."""
        k = np.atleast_2d(np.asarray(k, float))
        want = (*(('v', 'W', 's') if only is None else only), *more, *(() if filled is None else ('sea',)))
        want = tuple(x for x in want if x != 's' or self.S)
        if filled is not None:
            filled = filled / HARTREE if isinstance(filled, float) else filled + self.first
        home, way, q = self._closest(k)
        order = np.argsort(home, kind='stable')
        ends = np.flatnonzero(np.diff(home[order])) + 1
        parts = [x[i : i + TOGETHER] for x in np.split(order, ends) for i in range(0, len(x), TOGETHER)]

        def solve(some):
            p = self.patches[home[some[0]]]
            show = slice(self.first - p.first, self.first - p.first + self.n)
            return self._back(bands(p, q[some], filled, want, show), way[some])

        found = list(self.each(solve, parts))
        out = {}
        for name in found[0]:
            x = np.concatenate([f[name] for f in found])
            out[name] = np.empty_like(x)
            out[name][np.concatenate(parts)] = x
        return {**dict.fromkeys(('v', 'W', 's', 'sea')), **out}

    def _back(self, x, way):
        """The numbers at the momenta themselves from those at the images, in eV and Angstrom."""
        T, axial = self.turned[way], self.axial[way]
        out = {'e': x['e'] * HARTREE}
        for name, unit in (('v', HARTREE * BOHR), ('W', BOHR**2), ('s', 1), ('sea', BOHR**2)):
            if name in x:
                y = np.einsum('k...e,kde->k...d', x[name], T) * unit
                out[name] = y if name == 'v' else y * axial.reshape(-1, *[1] * (y.ndim - 1))
        if 'p' in x:
            p = np.where((self.signs[way] < 0)[:, None, None, None, None], x['p'].conj(), x['p'])
            p = np.einsum('kac,kbd,kulcd->kulab', T, T, p, optimize=True) * (HARTREE * BOHR) ** 2
            one, turning = (p[..., 0, 0] + p[..., 1, 1]).real, 2 * p[..., 0, 1].imag
            out['p'] = np.stack([one + turning, one - turning], axis=-1)
        return out

    # ---- the file
    def save(self, path):
        """Everything in one file. Single precision is enough for the matrices."""
        sizes = [len(p.e) for p in self.patches]
        parts = {
            name: np.concatenate([getattr(p, name).astype(np.complex64).ravel() for p in self.patches])
            for name in MATRICES
        }
        np.savez(
            path,
            reciprocal=self.reciprocal,
            grid=self.grid,
            start=self.start,
            turns=self.turns,
            signs=self.signs,
            level=self.level,
            flat=-1 if self.flat is None else self.flat,
            sizes=sizes,
            spin=bool(self.S),
            firsts=[p.first for p in self.patches],
            e=np.concatenate([p.e for p in self.patches]),
            rest=[p.rest for p in self.patches],
            **parts,
        )

    @classmethod
    def load(cls, path, each=map):
        with np.load(path) as f:
            x = dict(f)
        shapes = {**MATRICES, **({} if x['spin'] else {'S': (0,), 'dS': (3, 0)})}
        ends = np.cumsum(x['sizes'])
        patches = []
        for i, (n, end) in enumerate(zip(x['sizes'], ends)):
            before = int((x['sizes'][:i].astype(float) ** 2).sum())
            some = {
                name: x[name][
                    before * np.prod(s, dtype=int) : (before + n * n) * np.prod(s, dtype=int)
                ].reshape(*s, n, n)
                for name, s in shapes.items()
            }
            patches.append(
                Patch(first=int(x['firsts'][i]), e=x['e'][end - n : end], rest=x['rest'][i], **some)
            )
        flat = int(x['flat'])
        return cls(
            x['reciprocal'],
            x['grid'],
            x['start'],
            x['turns'],
            x['signs'],
            level=x['level'],
            flat=None if flat < 0 else flat,
            patches=patches,
            each=each,
        )


# of a Patch, with their first indices
MATRICES = {'A': (3,), 'B': (6,), 'up': (3,), 'down': (3,), 'S': (3,), 'dS': (3, 3)}


def inside(centres, images, allowed):
    """Which image of every step keeps closest to the wedge of the zone, by the rule of reduced.Wedge. centres [step, 3], images [way, step, 3], allowed [way,
    step]: which images there are."""
    x = centres + images
    size = np.where(allowed, (x**2).sum(axis=2), np.inf)
    return np.where(size < size.min(axis=0) + 1e-7, np.round(x @ AXIS, 8), -np.inf).argmax(axis=0)


def ways(crystal):
    """The symmetries of the crystal on momenta, k -> k @ turn, and -1 for those that run time backwards as well."""
    out = {tuple((s * R).ravel()): s for s in (-1, 1) for R in crystal.rotations}
    return np.array(list(out)).reshape(-1, 3, 3), np.array(list(out.values()))


def patches_of(basis, near, level, *, reach, flat, spacing, each=map, tell=lambda share: None):
    """(Patches, the current of the spin across a field or None) for the bands of a reduced.Reduced.

    near: the Fermi level of a metal or the two edges of the gap (Hartree). level: how many bands the electrons fill. reach: distance between the patches, spacing: of the
    mesh for the current of the spin (1/bohr). flat: the direction across a single layer. each: works like map."""
    c, window = basis.crystal, WINDOW / HARTREE
    length = np.linalg.norm(c.reciprocal, axis=1)
    grid = np.maximum(np.ceil(length / reach - 1e-9).astype(int), 1)
    if flat is not None:
        grid[flat] = 1
    start, share = c.kpoints(grid)
    start, S = basis.wedge(start), spins(basis)
    turns, signs = ways(c)
    zone = Zone(c.reciprocal, grid, start, [u.T for u in turns], flat)
    sweep = None
    if len(S):
        room = (near[-1] - near[0]) / 2 + window * (1 if len(near) == 1 else 0.6)
        levels = Levels(
            np.mean(near) + np.linspace(-room, room, 81),
            int(np.ceil(level - 1e-9)),
            near if len(near) == 2 else None,
        )
        finer = 2 * int(np.ceil((length / grid)[zone.free].max() / spacing / 2 - 1e-9))
        turned = np.linalg.inv(c.reciprocal) @ (turns * signs[:, None, None]) @ c.reciprocal
        sweep = Sweep(zone, turned, levels, c.volume, finer)
    done = []

    def around(i):
        centre = Centre(basis, S, start[i] @ c.reciprocal, near[0] - window, near[-1] + window)
        patch = centre.patch()
        found = sweep and sweep.around(centre, patch, start[i], share[i])
        done.append(i)
        tell(len(done) / len(start))
        return patch, found

    patches, found = zip(*each(around, range(len(start))))
    whole = Patches(c.reciprocal, grid, start, turns, signs, level=level, flat=flat, patches=patches)
    if sweep is None:
        return whole, None
    y, error = sweep.result(found)
    return whole, {
        'E': (levels.e * HARTREE).tolist(),
        'y': y.tolist(),
        'error': error.tolist(),
        'mesh': np.where(zone.free, sweep.meshes[0].size, 1).tolist(),
    }
