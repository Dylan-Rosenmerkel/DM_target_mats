"""The ground state: Hamiltonian at each momentum, its lowest states, and the density that agrees with them.

Two things make it fast, and neither changes the answer:
- Up to some hundred plane waves the Hamiltonian is a matrix, <G|V|G'> = V(G - G'), because multiplying by it uses the processor best. Beyond that the
  local potential is applied on a grid, by the matrix products of transform.py.
- Most of the work is done in single precision. Only the states themselves are multiplied in double precision; the corrections to them are small, so
  that their rounding errors do not count."""

import functools
import math
import typing

import numpy as np
from scipy.special import erfc

from . import functionals
from .lapack import divide_right, lowest_eigenpairs
from .layer import Layer
from .projectors import BOTH, Projectors, halves, joined
from .team import ALONE, SMALL
from .transform import Transform, Twins, pairs, turned

FULL = 400  # plane waves: smaller matrices are diagonalised outright
INSULATOR = 5  # a gap of this many smearing widths: the bands are filled or empty
ROOM = 1e9  # bytes for the projectors of all momenta; those that need more are made whenever they are used
MATRIX = 700  # plane waves: up to here the local potential is applied as a matrix
# Hartree: energies closer than this to the one of a state are not told apart by the preconditioner
SCALE = 0.5
TOP = 3e-3  # Hartree: residual of the states in the first steps
CARE = 0.02  # residual of the states over the root of the error of the density
CARE_SPIN = 0.01  # the same with spin-orbit coupling: PbTe needs 6 steps instead of 12, and fewer products with H in all
CROWD = 64  # electrons: with more of them the states must be better, because the errors of all states add up in the density
PATIENCE = 2  # steps in which the error must fall by the factor PROGRESS. Else the states must be better, too
PROGRESS = 4
STALE = 12  # steps that must halve the error in a cycle for which there is another way
UTMOST = 1 / 8  # of the first CARE: if that does not help, the errors of the states are not the reason
SHARE = 0.7  # of the change of the density that a step of the cycle takes over
# The same as long as there are no earlier steps: with d electrons 0.7 can throw the density far off
FIRST = 0.3
# In a metal the electrons screen long waves of charge, so less is taken over of those (screening, 1 / bohr). The empty part of a cell screens nothing:
# with the numbers for a full cell, slabs take up to twice as many steps, and with those for a slab long cells of a metal take half as many again
FULL_METAL = {'screening': 0.8, 'memory': 6, 'forget': 300}
METAL_AND_SPACE = {'screening': 0.3, 'memory': 12}
THIN = 5e-4  # electrons per bohr^3: no solid is thinner than that anywhere near its atoms, not even caesium with 0.0013 on average
NEAR = 3  # a first search as loose as this can already be the last one, if the density turns out to be right
EDGE = 3  # widths of the smearing above the Fermi level: a state there holds fewer than 3e-5 electrons
PAIRS = 8  # that a mixing passes on to that of a similar crystal
BLIND = 30  # so many times too loose a search tells nothing about the change of the density
NOISE = 0.1  # share of chance in the states a search starts from
ROUGH = 1e-4  # Hartree: residual that single precision reaches safely
WHOLE = 6000  # plane waves: larger matrices are never diagonalised outright, it would take minutes


def smear(x, kind='gauss'):
    """Occupation (0 to 1) at x = (mu - e) / width, and the energy correction per state in units of the width."""
    x = np.clip(x, -200, 200)
    if kind == 'gauss':
        return erfc(-x) / 2, -np.exp(-np.minimum(x * x, 200)) / (2 * math.sqrt(math.pi))
    if kind == 'cold':  # Marzari and Vanderbilt 1999
        y = x - 1 / math.sqrt(2)
        g = np.exp(-np.minimum(y * y, 200)) / math.sqrt(math.pi)
        return erfc(-y) / 2 + g / math.sqrt(2), y * g / math.sqrt(2)
    raise ValueError(f'unknown smearing {kind}')


def whole_bands(energies, n, spins=1, unpaired=None):
    """(number of full bands in each direction of the spin, the highest level in them, the lowest above them), for n full bands in all. Infinite where
    there is none. A magnet can divide them in many ways; this is the one with the widest gap, unless `unpaired` says how many more there are of the first
    kind. In a metal the second level is below the first. energies: [k, band], with the momenta of one direction after those of the other."""
    parts, most = energies.reshape(spins, -1, energies.shape[-1]), energies.shape[-1]
    highest = [np.append(-math.inf, x.max(axis=0)) for x in parts]
    lowest = [np.append(x.min(axis=0), math.inf) for x in parts]
    ways = [(n,)] if spins == 1 else [(a, n - a) for a in range(max(0, n - most), min(n, most) + 1)]
    if unpaired is not None:
        ways = [((n + unpaired) // 2, (n - unpaired) // 2)]
    levels = [
        (max(x[i] for x, i in zip(highest, way)), min(x[i] for x, i in zip(lowest, way))) for way in ways
    ]
    best = max(range(len(ways)), key=lambda i: levels[i][1] - levels[i][0])
    return ways[best], *map(float, levels[best])


def fill(energies, weights, electrons, width=0.0, kind='gauss', holds=2, spins=1, unpaired=None):
    """(occupations 0 to `holds` [k, band], Fermi level, energy correction). energies: [k, band]. holds: electrons in a full state. spins: 2 for a magnet,
    whose momenta stand in the list twice, see whole_bands(). unpaired: the electrons of each direction are kept apart, this many more with spin up. Each
    direction then has a Fermi level of its own, and the higher one is returned.

    Cold smearing fills states a little below the Fermi level with more than one electron per spin. The number of electrons therefore also comes out
    right with the Fermi level 0.93 widths above the highest filled band, although there is a gap. Such a filling changes with every meV and the
    cycle never settles, so across a gap the bands are filled as they are without smearing."""
    if unpaired is not None:
        parts = [
            fill(e, w, (electrons + more) / 2, width, kind, holds)
            for e, w, more in zip(np.split(energies, 2), np.split(weights, 2), (unpaired, -unpaired))
        ]
        f, levels, corrections = zip(*parts)
        return np.concatenate(f), max(levels), sum(corrections)
    n = electrons / holds
    filled = int(round(n))
    whole = abs(filled - n) < 1e-8
    if not width and not whole:
        raise ValueError('an odd number of electrons needs a smearing')
    counts, top, bottom = whole_bands(energies, filled, spins)
    if not width or (kind == 'cold' and whole and INSULATOR * width < bottom - top < math.inf):
        f = np.zeros_like(energies)
        for part, count in zip(f.reshape(spins, -1, f.shape[1]), counts):
            part[:, :count] = holds
        return f, (top + bottom) / 2 if width else top, 0.0
    a, b = energies.min() - 10 * width, energies.max() + 10 * width
    for _ in range(100):
        mu = (a + b) / 2
        count = weights @ smear((mu - energies) / width, kind)[0].sum(axis=1)
        a, b = (mu, b) if count < n else (a, mu)
    f, s = smear((mu - energies) / width, kind)
    return holds * f, mu, float(holds * width * weights @ s.sum(axis=1))


class Momentum:
    """The Hamiltonian at one momentum: H = kinetic + V(r) + B D B^+.

    A state is a column of coefficients of the plane waves; with spin-orbit coupling those for spin up come first and then those for spin down.

    single() multiplies states by it in single precision, which is enough to find them; double() gives the last digits. With an inversion centre at
    the origin all of it is real. Without one it is real at some momenta, such as zero, in terms of cosines and sines (see Twins)."""

    def __init__(self, crystal, k, m=None, twins=False, team=None, kept=BOTH, spin=0):
        """m: the plane waves. If they are not given, all below the cutoff at this momentum. twins: use cosines and sines where that makes all of it real.
        States of real numbers then hold their shares; those of complex numbers always hold plane waves, and own() goes from one to the other.
        team: who may help with the work. kept: which projectors stay in memory, see projectors.Piece. spin: in a magnet, 0 for electrons with spin up and 1
        for those with spin down."""
        c, self.spin = crystal, spin
        self.crystal, self.k, self.team = c, np.array(k, float), team or ALONE
        if m is None:
            m = c.m[(((c.m + self.k) @ c.reciprocal) ** 2).sum(axis=1) <= 2 * c.cutoff]
        self.m = m = m[np.lexsort(m.T[::-1])]  # neighbours in memory are neighbours in the matrix
        # the grid on which the product with V has room
        self.size = tuple(int(max(2 * r, w + r) + 1) for r, w in zip(c.reach, m.max(axis=0) - m.min(axis=0)))
        self.kinetic = (((m + self.k) @ c.reciprocal) ** 2).sum(axis=1) / 2
        self.parts = 2 if c.spinor else 1
        self.dimension = self.parts * len(m)
        whole = np.abs(2 * self.k - np.rint(2 * self.k)).max() < 1e-9
        self.twins = Twins(m, self.k) if twins and whole and not (c.real_matrix or c.spinor) else None
        self.kept = kept
        real = c.real_matrix or self.twins
        self.kind = np.dtype(float if real else complex)
        self.thin_kind = np.dtype(np.float32 if real else np.complex64)
        self.found = None  # its states, see solved()
        self.thin_kinetic = self.kinetic.astype(np.float32)[:, None]
        self.transforms = {}
        self.local = self.exact = None
        self.fock = self.thin_fock = None

    @functools.cached_property
    def orbitals(self):
        """Those of the shells with a Hubbard U, plane waves, or None."""
        shells = self.crystal.shells
        return shells and shells.projectors(self.m, (self.m + self.k) @ self.crystal.reciprocal)

    @functools.cached_property
    def P(self):
        """The same as this momentum has its states."""
        return self.twins.shares(self.orbitals).real if self.twins else self.orbitals

    @functools.cached_property
    def projectors(self):
        out = Projectors(self.crystal, self.m, self.k, self.twins, self.orbitals, self.kept, self.team)
        if self.crystal.shells:
            out.set(self.crystal.shells.nothing())
        return out

    def set(self, V, W=None, fock=None, shells=None):
        """Takes over the potential V(G), and W(G), the derivative of the energy by the kinetic energy of the electrons, if the functional has one:
        the kinetic part of H is then -div (1 + W) grad / 2. fock: see feel(). shells: the potentials of the shells with a Hubbard U. Those of a magnet may
        be given for both directions of the spin."""
        V, W, shells = self.crystal.felt(self.spin, V, W, shells)
        self.V, self.W = V, W
        if shells is not None:
            self.projectors.set(shells)
        kinetic = self.kinetic if W is None else self.kinetic * (1 + W[0].real)
        self.diagonal, self.fock = np.tile(kinetic, self.parts) + V[0].real + self.projectors.diagonal(), None
        self.feel(fock)
        self.grid = turned(self.crystal.real(V, self.size))
        self.thin_grid = self.grid.astype(np.float32)
        self.flow = None if W is None else turned(self.crystal.real(W, self.size))
        self.thin_flow = None if W is None else self.flow.astype(np.float32)
        self.local = self.exact = None
        if len(self.m) <= MATRIX:
            self.exact = self.between(np.arange(len(self.m)))
            self.local = self.exact.astype(self.thin_kind)

    def of_kind(self, x):
        """States as the numbers in which this momentum has them: real ones in a crystal with an inversion centre."""
        return (x.real if self.kind.kind == 'f' else x).astype(self.kind)

    def own(self, x):
        """States of plane waves as this momentum has them."""
        if not self.twins or not np.iscomplexobj(x):
            return x
        x = self.twins.shares(x)
        square = (x * x).sum(axis=0)  # real after a turn of the phase, which has no meaning
        return (x * np.exp(-0.5j * np.angle(square)).astype(x.dtype)).real

    def waves(self, x):
        """The plane waves of states."""
        return self.twins.waves(x) if self.twins and not np.iscomplexobj(x) else x

    def feel(self, fock):
        """From now on H contains the exact exchange - F F^+ with these vectors F (see exchange.py), or none."""
        if self.fock is not None:
            self.diagonal += (np.abs(self.fock) ** 2).sum(axis=1)
        self.fock = self.thin_fock = None
        if fock is not None:
            self.fock, self.thin_fock = fock, fock.astype(self.thin_kind)
            self.diagonal -= (np.abs(fock) ** 2).sum(axis=1)

    def forget(self):
        """Gives back the memory of the matrices: hundreds of megabytes over all momenta."""
        self.local = self.exact = self.grid = self.thin_grid = self.flow = self.thin_flow = None

    def between(self, some):
        """The kinetic energy and the local potential as a matrix between some of the plane waves, or of the cosines and sines."""
        if not self.twins:
            return self._between(some)
        t = self.twins
        with_twins = np.zeros(len(self.m), bool)
        with_twins[some] = True
        with_twins[t.a] |= with_twins[t.b]
        with_twins[t.b] |= with_twins[t.a]
        rows = np.flatnonzero(with_twins)
        t = Twins(self.m[rows], self.k)
        half = t.shares(self._between(rows))
        use = np.searchsorted(rows, some)
        return t.shares(half.conj().T).real[use][:, use]

    def _between(self, some):
        """The same for plane waves, <G|V|G'> = V(G - G')."""
        c, m = self.crystal, self.m[some]
        # V(G) on a box that holds every difference of two waves; it is 0 beyond the cutoff. label(G) - label(G') + zero = label(G - G')
        reach = np.maximum(c.reach, m.max(axis=0) - m.min(axis=0))
        step = np.array([(2 * reach[1] + 1) * (2 * reach[2] + 1), 2 * reach[2] + 1, 1])
        zero, label = reach @ step, m @ step
        difference = np.subtract.outer(label, label) + zero

        def between(f):
            table = np.zeros(np.prod(2 * reach + 1), float if c.real_matrix else complex)
            table[c.m @ step + zero] = f.real if c.real_matrix else f
            return table[difference]

        out = between(self.V)
        out.flat[:: len(label) + 1] += self.kinetic[some]
        if self.W is not None:
            q = (m + self.k) @ c.reciprocal
            out += (q @ q.T) * between(self.W) / 2
        return out

    def transform(self, single):
        if single not in self.transforms:
            self.transforms[single] = Transform(self.m, self.size, single)
        return self.transforms[single]

    def _on_grid(self, x, grid, single):
        """V x, state by state on the grid."""
        out, change = np.empty(x.shape, x.dtype, order='F'), self.transform(single)
        twins = None if np.iscomplexobj(x) else self.twins
        for i, j, one in pairs(x):
            y = change.grid(twins.waves(one) if twins else one)
            y *= grid
            y = change.waves(y)
            y = twins.shares(y) if twins else y
            if np.iscomplexobj(x):
                out[:, i] = y
            else:
                out[:, i:j].T[:] = (y.real, y.imag)[: j - i]
        return out

    def slopes(self, x, single=False):
        """-div W grad x / 2 for functions x [wave, function]."""
        out, kind = 0, np.float32 if single else float
        flow = self.thin_flow if single else self.flow
        for q in ((self.m + self.k) @ self.crystal.reciprocal).T.astype(kind):
            if self.twins and not np.iscomplexobj(x):
                out = out - self.twins.slope(self._on_grid(self.twins.slope(x, q), flow, single), q) / 2
            else:
                out = out + (q / 2)[:, None] * self._on_grid(q[:, None] * x, flow, single)
        return out

    def single(self, x):
        """H x in single precision."""

        def local(y):
            z = self.slopes(y, True) if self.flow is not None else 0
            return self.thin_kinetic * y + self._on_grid(y, self.thin_grid, True) + z

        y = halves(x, len(self.m))
        y = self.team.columns(local, y) if self.local is None else self.local @ y
        y = joined(y, x.shape[1]) + self.projectors(x)
        return y if self.fock is None else y - self.thin_fock @ (self.thin_fock.conj().T @ x)

    def potential(self, x):
        """V x in double precision."""
        return joined(self._on_grid(halves(x, len(self.m)), self.grid, False), x.shape[1])

    def double(self, x):
        """H x in double precision."""

        def local(y):
            z = self.slopes(y) if self.flow is not None else 0
            return self.kinetic[:, None] * y + self._on_grid(y, self.grid, False) + z

        y = halves(x, len(self.m))
        y = self.team.columns(local, y) if self.exact is None else self.exact @ y
        y = joined(y, x.shape[1]) + self.projectors(x)
        return y if self.fock is None else y - self.fock @ (self.fock.conj().T @ x)

    def matrix(self, some=None):
        """The Hamiltonian between some of the plane waves, or all of them, in double precision."""
        some = np.arange(len(self.m)) if some is None else some
        local = self.between(some) if self.exact is None else self.exact[some][:, some]
        H = np.kron(np.eye(self.parts), local) + self.projectors.matrix(some)
        if self.fock is not None:
            F = self.fock[np.concatenate([some + i * len(self.m) for i in range(self.parts)])]
            H -= F @ F.conj().T
        return H


def spins_of(crystal, k):
    """The direction of the spin that belongs to each momentum of a list. That of a magnet has all momenta twice, first for spin up, then for spin down."""
    return [int(i >= len(k) / crystal.spins) for i in range(len(k))]


class Points(list):
    """The Momentum at each of the momenta k of a crystal. helpers.Shared is the same in several processes. Therefore all work goes through every() and
    parts(), with functions that stand on their own in a module."""

    def __init__(self, crystal, k, each=ALONE, twins=True, room=None, spins=None):
        """each: the Team that shares the work. twins: see Momentum. room: for the projectors, see kept(). spins: of each momentum, see spins_of()."""
        room = kept(crystal, len(k)) if room is None else room
        super().__init__(
            Momentum(crystal, x, twins=twins, team=each, kept=room, spin=s)
            for x, s in zip(k, spins_of(crystal, k) if spins is None else spins)
        )
        self.crystal, self.each = crystal, each

    def every(self, f, *lists, **same):
        """[f(point, x, ..., **same)] with the entries x of the lists that belong to each point."""
        return list(self.each.momenta(functools.partial(f, **same), self, *lists, size=self.crystal.size))

    def parts(self, f, *lists, **same):
        """[f(points, *lists, **same)] for groups of momenta, which together are all of them, with their entries of the lists. Here it is one group."""
        return [f(self, *lists, **same)]


def orthonormal(x, team=ALONE):
    """The same space from vectors of length 1 at right angles, by a Cholesky factorisation: many times faster than the usual QR."""
    try:
        c = np.linalg.cholesky(team.overlap(x, x))
        return team.rows(lambda part: divide_right(part, c), x)
    except np.linalg.LinAlgError:  # some of them nearly depend on each other
        return np.linalg.qr(x)[0]


def guess(point, n):
    """n states to start from: the lowest ones between the FULL slowest plane waves, and a little of everything else. Without that, a state whose
    symmetry none of them has would never be found, and an empty one would be taken for it."""
    size = len(point.m)
    part = np.sort(np.argsort(point.diagonal[:size], kind='stable')[: max(FULL, 4 * n) // point.parts])
    out = np.zeros((point.dimension, n), point.thin_kind, order='F')
    rows = np.concatenate([part + i * size for i in range(point.parts)])
    x = lowest_eigenpairs(point.matrix(part), n)[1]
    chance = np.random.default_rng(0).normal(size=(x.shape[0], x.shape[1], 2)) @ (1, 1j)
    out[rows] = x + NOISE / math.sqrt(len(x)) * (chance if np.iscomplexobj(x) else chance.real)
    return orthonormal(out)


def spare(n):
    """States beyond the n wanted ones that a search takes along without finishing them. When the potential changes, levels change their order, and a
    state that comes down from above must be there to be found."""
    return max(3, n // 4)


def lowest(point, n, start=None, tol=1e-6, rounds=100, need=None):
    """The n lowest states at a Momentum: (energies, states [spin and wave, state], number of products with H). No residual |H x - e x| is above tol.
    The states are followed by some spare ones, which are good for the start of the next search only. need: how many states tol holds for, if not for
    all; for the others, which hold no electrons, ROUGH is enough.

    Block Davidson: the space grows by the preconditioned residuals of the states that are not finished. Single precision carries it as far as ROUGH.
    From there on the states are multiplied in double precision, and the corrections, whose share of a state is then below a thousandth, still in
    single precision. A search that is not finished after this many rounds gives way to the diagonalisation of the whole matrix, see whole()."""
    size = point.dimension
    start = start if start is None else point.own(start)
    if size > FULL and n <= size // 4:
        if start is None or start.shape[1] < n:
            start = guess(point, n + spare(n))
        products = done = 0
        # a start in double precision is already better than single precision can tell
        if not (start.dtype == point.kind and tol < ROUGH / 3):
            e, start, products, done = search(
                point.single, point, n, start.astype(point.thin_kind), max(tol, ROUGH), rounds
            )
        if tol < ROUGH:
            limits = np.where(np.arange(n) < (n if need is None else need), tol, ROUGH)
            e, start, more, done = search(point.double, point, n, start.astype(point.kind), limits, rounds)
            products += more
        if done:
            return e[:n].astype(float), start, products
    return *whole(point, n), 0


def whole(point, n):
    """(energies, states) of the n lowest ones, from the whole matrix."""
    if point.dimension > WHOLE:
        raise RuntimeError(
            f'the search for {n} states among {point.dimension} plane waves did not come to an end'
        )
    return lowest_eigenpairs(point.matrix(), n)


def outside(held, x):
    """The states that x has more than `held`, whose space it contains. They are not simply the last ones of x: an empty state may have come down under a
    filled one, or states of the same energy may be mixed differently."""
    return x @ np.linalg.qr(x.conj().T @ held, 'complete')[0][:, held.shape[1] :]


def above(point, held, start, n, tol):
    """The n lowest states above the filled ones, `held`, which must be converged: (energies, states and some spare ones). Only the few new states are
    multiplied with H. start: states that may be close to them. tol: the largest residual, but not below ROUGH."""
    held = point.own(held).astype(point.thin_kind)
    size, filled = point.dimension, held.shape[1]
    if size > FULL and filled + n <= size // 4:
        start = np.hstack([point.own(start), guess(point, filled + n)]).astype(point.thin_kind)
        e, x, _, done = search(point.single, point, n, start, max(tol, ROUGH), 100, held)
        if done:
            return e[:n].astype(float), x
    e, x = whole(point, filled + n)
    new = outside(held, x)
    part = x.conj().T @ new
    e, turn = np.linalg.eigh(part.conj().T @ (e[:, None] * part))
    return e, (new @ turn).astype(point.thin_kind)


def lowest_empty(point, states, fock, *, V, W, U, filled, n, tol):
    """(energies, plane waves of the lowest) of the n states above the filled ones, which are the first of `states`. Nothing for states None: not every
    momentum has to be looked at."""
    if states is None:
        return None
    point.set(V, W, fock, U)
    e, x = above(point, states[:, :filled], states[:, filled:], n, tol)
    point.forget()
    return e[:n], point.waves(x)


class Space:
    """Vectors V at right angles to each other, their products W with H, and the matrix h = V^+ W, in memory that has room for more of them."""

    def __init__(self, room, V, W, team):
        self.team, self.count = team, 0
        self.V, self.W = (np.empty((len(V), room), V.dtype, order='F') for _ in range(2))
        self.h = np.zeros((room, room), V.dtype)
        self.set(V, W, team.overlap(V, W))

    def set(self, V, W, h):
        self.count = n = V.shape[1]
        self.V[:, :n], self.W[:, :n], self.h[:n, :n] = V, W, h

    def add(self, t, w):
        """More vectors t with their products w."""
        n, m = self.count, self.count + t.shape[1]
        # from the products of the older ones, not from that of the new ones: its rounding error would stay in the residuals for good
        side = self.team.overlap(self.W[:, :n], t)
        self.h[:n, n:m], self.h[n:m, :n], self.h[n:m, n:m] = side, side.conj().T, self.team.overlap(t, w)
        self.V[:, n:m], self.W[:, n:m], self.count = t, w, m

    def levels(self):
        """(energies, vectors in terms of V)"""
        e, y = np.linalg.eigh(self.h[: self.count, : self.count])
        return e, y.astype(self.V.dtype)

    def states(self, y):
        return self.team.times(self.V[:, : self.count], y)

    def products(self, y):
        return self.team.times(self.W[:, : self.count], y)

    def without(self, t):
        """t less its part in this space."""
        V = self.V[:, : self.count]
        return t - self.team.times(V, self.team.overlap(V, t))


def search(product, point, n, start, limit, rounds, held=None):
    """One stage of lowest(): (energies, states, products, whether every residual is below the limit). product: H x for the states to start from; the
    corrections always get the one in single precision. limit: one for all n states or one for each. held: states that H leaves among themselves; the
    search stays at right angles to them."""
    kind, team, products = start.dtype, point.team, 0
    exact, space, limits = kind == point.kind, None, np.zeros(n) + limit

    def free(x):
        return x if held is None else x - team.times(held, team.overlap(held, x))

    def residuals(which):
        """H x - e x for these states, and their lengths."""
        r = space.products(y[:, which])
        r -= space.states(y[:, which]) * e[which].astype(r.real.dtype)
        r = free(r)
        return r, np.linalg.norm(r, axis=0)

    def corrections(r, energies):
        """The residuals over an estimate of H - e (Teter, Payne and Allan), as vectors of length 1."""
        real = r.real.dtype.type
        shape, levels = (point.diagonal / SCALE).astype(real)[:, None], (energies / SCALE).astype(real)
        many = max(1, SMALL // len(r))  # columns that fit into the fast memory

        def of(i):
            z = shape - levels[i : i + many]
            x = r[:, i : i + many] / (0.5 * (1 + z + np.sqrt(1 + (z - 1) ** 2)))
            x /= np.linalg.norm(x, axis=0)
            return x

        return np.hstack(list(team(of, range(0, len(levels), many))))

    for _ in range(rounds):
        if space is None:
            V = orthonormal(free(start), team)
            if held is not None:  # where little is left of a vector, the rounding errors in it count
                V = orthonormal(free(V), team)
            space = Space(max(5 * n, V.shape[1]), V, product(V), team)
            which, grown = np.arange(n), False
            products += V.shape[1]
        e, y = space.levels()
        r, size = residuals(which)
        if not grown:  # an exact product: the rounding errors of the corrections that follow allow some seven digits from here
            floor = 1e-4 * size.max() if exact else 0.0
        todo = np.flatnonzero(size > np.maximum(limits[which], floor))
        if not len(todo) and len(which) < n:  # those that were finished before have moved a little, too
            which = np.arange(n)
            r, size = residuals(which)
            todo = np.flatnonzero(size > np.maximum(limits[which], floor))
        if not len(todo):
            x = space.states(y[:, : n + spare(n)])
            if not grown or floor <= limits.min():
                return e, x, products, True
            start, space = x, None
            continue
        which = which[todo]
        if space.count + len(todo) > 5 * n:
            space.set(space.states(y[:, : 2 * n]), space.products(y[:, : 2 * n]), np.diag(e[: 2 * n]))
        t = corrections(r[:, todo], e[which])
        for _ in range(2):
            t = orthonormal(space.without(free(t)), team)
        w = point.single(t.astype(point.thin_kind)).astype(kind)
        products += len(todo)
        space.add(t, w)
        grown = True
    e, y = space.levels()
    return e, space.states(y[:, : n + spare(n)]), products, False


def filled(crystal):
    """The part of the cell where there are electrons: 1 in a crystal, less with empty space around a molecule or a layer."""
    return max(np.mean(crystal.real(crystal.from_atoms('density')) > THIN), 1e-3)


class Mixer:
    """Pulay mixing of the density, with the error measured by its electrostatic energy. rho: [1, plane wave], or [2, plane wave] with the density of
    the kinetic energy, whose error is that of the density it would have in an even gas, times the exchange energy between two such errors. A magnet
    has each of them for spin up and for spin down. What is mixed is their sum and their difference: only the sum has an electrostatic energy, and only
    the sum is screened. An error of the difference counts like one of the sum with a wave length of one bohr. packed() makes one row of numbers of it
    all and of the occupations of the shells with a Hubbard U.

    forget: steps whose error is this many times that of the best one are left out. With smeared occupations they belong to another filling of the
    levels, and the mixing assumes that all steps answer to the density in the same way."""

    def __init__(self, crystal, share=0.7, screening=0.0, memory=8, forget=None, rows=1):
        g2, self.rows, self.count, self.spins = crystal.g2, rows, rows * len(crystal.g2), crystal.spins
        # Fermi momentum squared of an even gas that fills the part of the cell where there are electrons
        flat = (3 * np.pi**2 * crystal.electrons / crystal.volume / filled(crystal)) ** (2 / 3)
        charge, even = np.where(g2 > 1e-10, 1 / np.maximum(g2, 1e-10), 0), np.ones(len(g2))
        moving = even / (4 * flat * (0.3 * flat) ** 2)
        screened = g2 / (g2 + screening**2) if screening else np.where(g2 > 1e-10, 1.0, 0)
        if self.spins == 1:
            weights, steps = [charge, moving], [screened, even]
        else:
            weights, steps = [charge, even / (2 * np.pi) ** 2, moving, moving], [screened, even, even, even]
        self.weight, self.step = np.ravel(weights[:rows]), share * np.ravel(steps[:rows])
        if crystal.shells:
            cost = crystal.shells.weights() / (2 * np.pi * crystal.volume)
            self.weight, self.step = (
                np.append(self.weight, cost),
                np.append(self.step, np.full(len(cost), share)),
            )
        self.memory, self.forget, self.old, self.change, self.known = memory, forget, [], [], []

    def learn(self, known):
        """Takes over what pairs() of another mixing has returned. The electrons of a similar crystal give nearly the same answer."""
        self.known = known

    def pairs(self):
        """[(difference of two densities, difference of their changes)]: what the steps say about the answer of the electrons."""
        x, change = self.old[-1], self.change[-1]
        return [(a - x, b - change) for a, b in zip(self.old[:-1], self.change[:-1])][-PAIRS:]

    def restart(self):
        """Forgets all steps: what they say about the answer of the electrons is no longer true."""
        self.old, self.change, self.known = [], [], []

    def packed(self, rho, shells):
        if self.spins == 2:
            up, down = rho[::2], rho[1::2]
            rho = np.stack([up + down, up - down], axis=1)
        return np.append(rho.ravel(), shells)

    def unpacked(self, x):
        """(rho, occupations of the shells)."""
        rho, shells = x[: self.count].reshape(self.rows, -1), x[self.count :].real
        if self.spins == 2:
            both, more = rho[::2], rho[1::2]
            rho = np.stack([both + more, both - more], axis=1).reshape(self.rows, -1) / 2
        return rho, shells

    def error(self, d):
        return float((self.weight * np.abs(d) ** 2).sum())

    def __call__(self, x, change):
        """The next one, from the last one and what the electrons made of it."""
        if self.known:
            self.old, self.change = [x + a for a, _ in self.known], [change + b for _, b in self.known]
            self.memory, self.known = self.memory + len(self.known), []
        self.old.append(x)
        self.change.append(change)
        self.old, self.change = self.old[-self.memory :], self.change[-self.memory :]
        if self.forget:
            errors = [self.error(d) for d in self.change]
            keep = [i for i, x in enumerate(errors) if x <= self.forget * min(errors) or i == len(errors) - 1]
            self.old, self.change = [self.old[i] for i in keep], [self.change[i] for i in keep]
        n = len(self.old)
        # Complex numbers as pairs of real ones
        parts = (np.array(self.change) * np.sqrt(self.weight)).view(float)
        A = parts @ parts.T
        scale = np.sqrt(np.maximum(A.diagonal(), 1e-300))
        M = np.ones((n + 1, n + 1))
        M[:n, :n], M[n, n] = A / scale[:, None] / scale, 0
        M[n, :n] = M[:n, n] = 1 / scale
        c = np.linalg.lstsq(M, np.eye(n + 1)[n], rcond=1e-14)[0][:n] / scale
        step = self.step * (FIRST / SHARE if n == 1 else 1)
        return c @ np.array(self.old) + step * (c @ np.array(self.change))


class Energy:
    """The parts of the energy that depend on the density, and the potential that follows from it."""

    def __init__(self, crystal, functional='PBE', team=ALONE):
        c = self.crystal = crystal
        self.team = team
        by_name = isinstance(functional, str)
        self.functional = functionals.functional(functional, c.spins == 2) if by_name else functional
        self.local = c.from_atoms('local')
        self.core = c.from_atoms('core')
        self.coulomb = np.where(c.g2 > 1e-10, 4 * np.pi / np.maximum(c.g2, 1e-10), 0)
        self.layer = None if c.layer is None else Layer(c, c.layer)
        self.core_kinetic = c.from_atoms('kinetic') if self.functional.tau else None
        self.pieces = [(f, c.finer(x) if x > 1 else c.grid) for x, f in self.functional.by_grid()]

    def _exchange_correlation(self, rho):
        """(energy of the cell, potential V(G) on the density, W(G) on the density of the kinetic energy or None). The density is known exactly at
        the points of any grid. The integral over a functional of it is not, and some functionals need more points for it than others. In a magnet half of
        the inner electrons belong to each direction of the spin."""
        c, team = self.crystal, self.team
        total = rho[: c.spins] + self.core / c.spins
        E, V, W = 0.0, np.zeros(total.shape, complex), None
        for f, grid in self.pieces:
            asked = [(n, g) for n in total for g in (None, *c.G.T)]
            found = team(lambda x: c.real(x[0] if x[1] is None else 1j * x[1] * x[0], grid), asked)  # noqa: B023
            found = np.array(list(found)).reshape(c.spins, 4, *grid)
            n, slope = found[:, 0], found[:, 1:]
            tau = None
            if f.tau:
                tau = np.array([c.real(x + self.core_kinetic / c.spins, grid) for x in rho[c.spins :]])
            e, by_n, flow, by_t = _of_slopes(f, n, slope, tau, c.cell, team)
            E += c.volume * e.mean()
            asked = [(s, i) for s in range(c.spins) for i in range(3)]
            by_slope = team(lambda x: -1j * c.G[:, x[1]] * c.waves(flow[x]), asked)  # noqa: B023
            by_slope = np.array(list(by_slope)).reshape(c.spins, 3, -1)
            V += np.array([c.waves(x) for x in by_n]) + by_slope.sum(axis=1)
            if by_t is not None:
                by_t = np.array([c.waves(x) for x in by_t])
                W = by_t if W is None else W + by_t
        return (E, V, W) if c.spins == 2 else (E, V[0], None if W is None else W[0])

    def __call__(self, rho):
        """({local, hartree, xc} energies, potential V(G), its counterpart W(G) for the kinetic energy or None) for the density rho(G), a row, or two
        rows with the density of the kinetic energy. In a magnet there are two rows of each of them, for spin up and for spin down."""
        c = self.crystal
        n = rho[: c.spins].sum(axis=0)
        hartree = self.coulomb * n
        E, xc, W = self._exchange_correlation(rho)
        V = self.local + hartree + xc
        energies = {
            'local': c.volume * np.vdot(n, self.local).real,
            'hartree': c.volume * np.vdot(n, hartree).real / 2,
            'xc': E,
        }
        if self.layer:
            energies['layer'], step = self.layer(n)
            V += step
        return energies, V, W

    def electrostatic(self, rho):
        """The part of V(G) without exchange and correlation, for a density rho(G): what ions and electrons do to an electron."""
        V = self.local + self.coulomb * rho
        return V + self.layer(rho)[1] if self.layer else V


def _of_slopes(f, n, slope, tau, cell, team):
    """(energy per volume, its derivatives by the densities n [spin, ...], by their slopes [spin, direction, ...], and by the kinetic energies tau [spin, ...]
    or None) of a functional f."""
    if len(n) == 1:
        e, by_n, by_s, by_t = f(
            n[0], (slope[0] ** 2).sum(axis=0), None if tau is None else tau[0], cell, team
        )
        return e, by_n[None], 2 * by_s * slope, None if by_t is None else by_t[None]
    up, down = slope
    sigma = np.array([(up * up).sum(axis=0), (up * down).sum(axis=0), (down * down).sum(axis=0)])
    e, by_n, by_s, by_t = f(n, sigma, tau, cell, team)
    return e, by_n, np.array([2 * by_s[0] * up + by_s[1] * down, 2 * by_s[2] * down + by_s[1] * up]), by_t


def density_of(point, states, weights):
    """sum w |psi|^2 on the grid of the momentum. With an inversion centre only the even part of it is right: the symmetries take care of the rest."""
    use = weights > 1e-12
    change, team = point.transform(True), point.team
    states = halves((point.own(states[:, use]) * np.sqrt(weights[use])).astype(point.thin_kind), len(point.m))

    def of_some(r):
        out = np.zeros([point.size[i] for i in (2, 0, 1)], np.float32)
        for _, _, x in pairs(states[:, r[0] : r[1]]):
            y = change.grid(point.twins.waves(x) if point.twins else x)
            out += y.real**2 + y.imag**2
        return out

    parts = [(0, states.shape[1])] if states.size < SMALL else team.ranges(states.shape[1], 2)
    return sum(team(of_some, parts)).transpose(1, 2, 0) / point.crystal.volume


def solved(point, start, fock, need, *, V, W, U, bands, limit, look):
    """Finds the `bands` lowest states in new potentials and keeps them, with some spare ones, as point.found: (energies, number of products with H).
    start: states that may be close, if not the last ones. fock: see Momentum.feel(). need: see lowest(). look: also for states whose
    symmetry is missing at the start."""
    point.set(V, W, fock, U)
    start = point.found if start is None else start
    if look and start is not None and point.dimension > FULL:
        start = np.hstack([start, guess(point, bands)])
    e, point.found, products = lowest(point, bands, start, limit, need=need)
    point.forget()
    return e, products


def waves_of(point):
    """The plane waves of the states of the last search."""
    return point.waves(point.found)


def densities(points, weights, kinetic):
    """[1 or 2, plane wave]: the density of the states of the last search, and that of their kinetic energy, not symmetrised. In a magnet there is one row for
    spin up and one for spin down of each. weights: of all states."""
    c, out = points.crystal, []
    states = [p.found[:, : len(w)] for p, w in zip(points, weights)]
    for count in (density_of, kinetic_of) if kinetic else (density_of,):
        boxes = [{} for _ in range(c.spins)]  # one for each size of grid
        for p, box in zip(points, points.each.momenta(count, points, states, weights, size=c.size)):
            mine = boxes[p.spin]
            mine[p.size] = mine.get(p.size, 0.0) + box.astype(float)
        out += [sum((c.waves(box) for box in mine.values()), np.zeros(len(c.m), complex)) for mine in boxes]
    return np.array(out)


def in_shells(points, weights):
    """The occupations of the shells with a Hubbard U by the states of the last search, not symmetrised."""
    shells, out = points.crystal.shells, []
    for spin in range(points.crystal.spins):
        parts = [
            shells.of_state(p.P, p.found[:, : len(w)], w) for p, w in zip(points, weights) if p.spin == spin
        ]
        out += [sum(x) for x in zip(*parts)] or shells.nothing()
    return out


def kinetic_of(point, states, weights):
    """The density of the kinetic energy, sum w |grad psi|^2 / 2, on the grid of the momentum."""
    q = np.tile((point.m + point.k) @ point.crystal.reciprocal, (point.parts, 1)).T
    if point.twins:
        x = point.own(states)
        return sum(density_of(point, point.twins.slope(x, a), weights) for a in q) / 2
    return sum(density_of(point, states * x[:, None], weights) for x in q) / 2


def localisation(result):
    """The electron localisation function of Becke and Edgecombe (J. Chem. Phys. 92, 5397 (1990)) of a ground state, on the grid of the density: 1 where
    electrons keep to themselves in pairs, 1/2 where they are as spread out as in an even electron gas."""
    c, boxes = result['crystal'], {}
    for p, x, w, f in zip(result['points'], result['states'], result['weights'], result['occupations']):
        boxes[p.size] = boxes.get(p.size, 0.0) + kinetic_of(p, x, w * f).astype(float)
    kinetic, alone, even = c.real(c.symmetrise(sum(c.waves(box) for box in boxes.values()))), 0.0, 0.0
    for spin in range(2):  # without magnetism both halves are the same
        rho = result['rho'][spin] if c.spins == 2 else result['density'] / 2
        n = np.maximum(c.real(rho), 5e-11)
        alone = alone + sum(c.real(1j * g * rho) ** 2 for g in c.G.T) / (8 * n)
        even = even + 0.3 * (6 * np.pi**2) ** (2 / 3) * n ** (5 / 3)
    return 1 / (1 + ((kinetic - alone) / even) ** 2)


# What carried() needs of a ground state
START = ('crystal', 'rho', 'k', 'waves', 'starts', 'occupations', 'shells')


def taken_over(crystal, other, f):
    """f(G) of another crystal, as a function in this one: the same number of electrons, and the same place in a cell whose origin has moved."""
    c, b = crystal, other
    shift = c.moved - b.moved
    if len(c.m) == len(b.m) and np.array_equal(c.m, b.m) and np.abs(shift).max() < 1e-12:
        return f * (b.volume / c.volume)
    out, to = np.zeros(len(c.m), complex), c.index(b.m)
    out[to[to >= 0]] = (f * np.exp(-2j * np.pi * b.m @ shift) * b.volume / c.volume)[to >= 0]
    return out


def states_from(crystal, point, other, m, x):
    """States x at the same momentum of another crystal, with the plane waves m, as a start for this point. None if they cannot be one."""
    c, p, shift = crystal, point, crystal.moved - other.moved
    still = np.abs(shift).max() < 1e-12
    if c.real_matrix and (np.iscomplexobj(x) or not still):
        return None
    if still and c.spinor == other.spinor and len(m) == len(p.m) and np.array_equal(m, p.m):
        return p.own(x)
    where = np.full(len(c.m), -1)
    where[c.index(p.m)] = np.arange(len(p.m))
    to = c.index(m)
    to = np.where(to >= 0, where[to], -1)
    count, x = x.shape[1], halves(x, len(m))
    y = np.zeros((len(p.m), x.shape[1]), np.float32 if c.real_matrix else np.complex64, order='F')
    phase = 1.0 if c.real_matrix else np.exp(-2j * np.pi * (m + p.k) @ shift)[:, None]
    y[to[to >= 0]] = (x * phase)[to >= 0]
    if c.spinor and not other.spinor:  # every state once with spin up and once with spin down
        both = np.zeros((2 * len(y), 2 * y.shape[1]), y.dtype, order='F')
        both[: len(y), ::2] = both[len(y) :, 1::2] = y
        y, count = both, 2 * count
    return p.own(joined(y, count))


def carried(crystal, points, before):
    """(density with that of the kinetic energy if there is one, occupations of the shells with a Hubbard U, states at every momentum) to start from, out of the
    ground state of the same atoms at slightly other places, in a slightly other cell, with another cutoff, or without the spin-orbit coupling that the
    crystal has. before: the entries START of its result. The free atoms go with their nuclei; what the crystal has changed about them is taken over."""
    c, b = crystal, before['crystal']
    rho = np.array([taken_over(c, b, x) for x in before['rho'] - in_rows(b.free_atoms(), len(before['rho']))])
    rho += in_rows(c.free_atoms(), len(rho))
    held = c.shells.carried(before['shells'], b) if c.shells else np.zeros(0)
    states = [None] * len(points)
    if len(points) == len(before['k']) and np.allclose([p.k for p in points], before['k'], rtol=0, atol=1e-9):
        states = [states_from(c, p, b, m, x) for p, m, x in zip(points, before['waves'], before['starts'])]
    return rho, held, states


def in_rows(density, rows):
    """The density with so many rows, the others of which are zero."""
    return np.concatenate([density, np.zeros((rows - len(density), density.shape[1]))])


def even_gas(crystal, rho):
    """The density of the kinetic energy of electrons that are spread out almost evenly, with the first correction for the slope of the density. Where the
    density falls off steeply, as around a molecule, it is that of one orbital: no electrons can have less. rho: of electrons with both directions of the
    spin; for those with one of them [spin, plane wave]."""
    c = crystal
    if (
        rho.ndim == 2
    ):  # the others do not matter, so it is half of what twice as many electrons with both directions have
        return np.array([even_gas(c, len(rho) * x) / len(rho) for x in rho])
    n = c.real(rho)
    some = (
        n > 1e-6
    )  # a rough density also dips below zero, and dividing by next to nothing would give electrons at any speed
    n = np.where(some, n, 1e-6)
    slopes = sum(c.real(1j * g * rho) ** 2 for g in c.G.T)
    return c.waves(
        np.maximum(0.3 * (3 * np.pi**2) ** (2 / 3) * n ** (5 / 3) + slopes / (72 * n), slopes / (8 * n))
        * some
    )


def kept(crystal, count):
    """Which projectors of this many momenta there is room for: those in single and in double precision, the first alone, or none."""
    waves, numbers = len(crystal.m) / 8, sum(2 * l + 1 for p in crystal.kinds for l in p.l)
    size = 8 * waves * numbers * count
    return BOTH if 3 * size < ROOM else (True,) if size < ROOM else ()


def most_states(crystal, k):
    """How many states there are at the momentum with the fewest plane waves."""
    c = crystal
    waves = min(np.count_nonzero((((c.m + q) @ c.reciprocal) ** 2).sum(axis=1) <= 2 * c.cutoff) for q in k)
    return waves * (2 if c.spinor else 1)


class Potentials(typing.NamedTuple):
    """What a density does to the electrons, and the parts of the energy that depend on the density."""

    parts: dict
    V: np.ndarray  # on the density
    W: np.ndarray | None  # on the density of the kinetic energy
    U: list | None  # on the shells with a Hubbard U

    def inside(self, c, rho, held):
        """The energy of the electrons with this density in these potentials."""
        slow = 0 if self.W is None else np.vdot(self.W, rho[c.spins :]).real
        return c.volume * (np.vdot(self.V, rho[: c.spins]).real + slow) + (
            c.shells.inside(self.U, held) if c.shells else 0
        )


class Cycle:
    """The way to the density that brings about itself, step by step: solve(), respond(), and forward() until settled().

    rho and held go into a step: the density, with that of the kinetic energy where it is needed, and the occupations of the shells with a Hubbard U;
    now: their potentials. new and new_held are what the electrons make of them, change is the difference, error its electrostatic energy.
    e, f, level: energies of the states, their occupations, and the Fermi level. For the other arguments see ground_state()."""

    def __init__(self, c, k, w, points, energy, *, width, smearing, bands, tol, fock, look):
        self.c, self.k, self.w, self.points, self.energy = c, k, w, points, energy
        self.width, self.smearing, self.tol, self.fock, self.look = width, smearing, tol, fock, look
        more = (
            0 if c.moments is None else abs(c.moments.sum())
        )  # electrons with one direction of the spin than with the other
        filled = int(math.ceil((c.electrons + more) / c.room - 1e-9))
        self.bands = bands or (max(filled + 8 // c.room, int(1.2 * filled)) if width else filled)
        self.nothing = [None] * len(k)
        self.care = (CARE_SPIN if c.spinor else CARE) / math.sqrt(max(1, c.electrons / CROWD))
        self.utmost, self.best, self.idle = UTMOST * self.care, math.inf, 0
        self.levels = self.drawn = self.level = (
            None  # of the last search: the energies, the potentials, the Fermi level
        )

    def start(self, before, kinetic):
        """The first density, from the free atoms or from an earlier result."""
        c, self.starts, self.error = self.c, self.nothing, 1e-2
        if before is None:
            rho, held = c.free_atoms(), c.shells.free() if c.shells else np.zeros(0)
        elif isinstance(before, dict):
            rho, held, self.starts = carried(c, self.points, before)
        else:
            rho, held, self.starts, expected = before.start(c, self.points, self.points.each)
            if expected is not None:
                # the states need not be better than the density, nor worse than the last step wants them
                self.error = max(expected, NEAR**2 * self.tol)
        rho, tau = (np.array([c.symmetrise(x) for x in y]) for y in (rho[: c.spins], rho[c.spins :]))
        self.held = c.shells.symmetrised(c.shells.split(held)) if c.shells else held
        rho *= c.electrons / (rho[:, 0].real.sum() * c.volume)
        if kinetic:
            rho = np.concatenate([rho, tau if len(tau) else even_gas(c, rho)])
        self.rho, self.kinetic = rho, kinetic
        more = {} if not self.width else FULL_METAL if filled(c) > 0.95 else METAL_AND_SPACE
        self.mix = Mixer(c, SHARE, rows=len(rho), **more)
        if before is not None and not isinstance(before, dict):
            self.mix.learn(before.pairs_for(c))
        self.now = self.potentials(self.rho, self.held)

    def potentials(self, rho, held):
        parts, V, W = self.energy(rho)
        if not self.c.shells:
            return Potentials(parts, V, W, None)
        parts['hubbard'], U = self.c.shells.energy(held)
        return Potentials(parts, V, W, U)

    def reach(self):
        """No level can move further than the potential changes at the point where it changes most (Weyl)."""
        c, a, b = self.c, self.now, self.drawn
        if b is None:
            return math.inf
        change = lambda f: max(np.abs(c.real(x)).max() for x in np.atleast_2d(f))  # noqa: E731
        by = change(a.V - b.V)
        if c.shells:
            by += max(np.linalg.norm(x - y, 2) for x, y in zip(a.U, b.U))
        return by if a.W is None else by + c.cutoff * change(a.W - b.W)

    def solve(self):
        """The states in the potentials of now. False: there were too few of them to hold all electrons, so this step has to be done again."""
        self.limit = max(1e-8, min(TOP, self.care * math.sqrt(self.error)))
        need, last = self.nothing, self.levels
        if self.width and last is not None:
            # what was so far above the Fermi level holds no electrons after this change of the potential either
            empty = self.level + EDGE * self.width + 2 * self.reach() + ROUGH
            need = [max(1, np.count_nonzero(x < empty)) for x in last]
        # a search does not find a state whose symmetry is missing at the start, and the order of the levels may have changed
        found = self.points.every(
            solved,
            self.starts,
            self.fock or self.nothing,
            need,
            V=self.now.V,
            W=self.now.W,
            U=self.now.U,
            bands=self.bands,
            limit=self.limit,
            look=self.look and last is None,
        )
        self.starts = self.nothing
        e, self.products = zip(*found)
        e, bound = np.array(e), 2 * self.limit + self.reach()
        if last is not None and any(np.abs(a[:n] - b[:n]).max() > bound for a, b, n in zip(e, last, need)):
            self.mix.restart()  # a state was found that had been missing until now
        self.e = self.levels = e
        self.drawn = self.now
        self.f, self.level, self.smeared = fill(
            e,
            self.w,
            self.c.electrons,
            self.width,
            self.smearing,
            self.c.holds,
            self.c.spins,
            self.c.unpaired,
        )
        return not self.width or e[:, -1].min() >= self.level + EDGE * self.width or not self.more_bands()

    def more_bands(self):
        """Somewhere the highest band still holds electrons, and those above it, which nobody has computed, would as well. False: there are no more."""
        most = most_states(self.c, self.k)
        if self.bands >= most:
            return False
        self.bands, self.look, self.levels = min(self.bands + max(2, self.bands // 4), most), True, None
        return True

    def respond(self):
        """The density of the states that were found."""
        c, shares = self.c, self.w[:, None] * self.f
        new = sum(self.points.parts(densities, shares, kinetic=self.kinetic))
        self.new, self.new_held = np.array([c.symmetrise(x) for x in new]), self.held
        # the rounding of single precision
        self.new[: c.spins] *= c.electrons / (self.new[: c.spins, 0].real.sum() * c.volume)
        if c.shells:
            self.new_held = c.shells.symmetrised([sum(x) for x in zip(*self.points.parts(in_shells, shares))])
        self.change = self.mix.packed(self.new - self.rho, self.new_held - self.held)
        self.error = self.mix.error(self.change) * 2 * np.pi * c.volume

    def total(self, rho, held, parts):
        """(total energy, the part of the single electrons): with the density that went into the step the functional of Harris and Foulkes, with
        the one that came out, and its parts, that of Kohn and Sham."""
        single = float((self.w[:, None] * self.f * self.e).sum()) - self.now.inside(self.c, rho, held)
        return single + sum(parts.values()) + self.c.ewald + self.smeared, single

    def settled(self):
        return self.error < self.tol and self.limit < 4 * self.care * math.sqrt(self.tol)

    def next(self):
        """The density for the next step, from all the steps until now."""
        return self.mix.unpacked(self.mix(self.mix.packed(self.rho, self.held), self.change))

    def forward(self):
        """Goes on to the next density, unless the states were too rough to say anything about it."""
        error = self.error
        if error < self.best / PROGRESS or self.limit == TOP:
            self.best, self.idle = error, 0
        else:
            self.best, self.idle = min(self.best, error), self.idle + 1
        if self.idle == PATIENCE:  # the change of the density may be nothing but the errors of the states
            self.care, self.idle = max(self.care / 2, self.utmost), 0
        if self.limit <= BLIND * self.care * math.sqrt(max(error, self.tol)):
            self.rho, self.held = self.next()
            self.now = self.potentials(self.rho, self.held)


def stale(errors):
    """Whether a cycle gets nowhere: its last steps have not even halved the error. Of 768 cycles that settled this holds for one, and those
    that did not settle in 60 steps are found out after 17 to 36."""
    return len(errors) > STALE + 5 and 2 * min(errors[-STALE:]) > min(errors[:-STALE])


def ground_state(
    crystal,
    size,
    *,
    shift=(0, 0, 0),
    functional='PBE',
    width=0.0,
    smearing='gauss',
    bands=None,
    tol=5e-10,
    rounds=60,
    log=None,
    before=None,
    each=ALONE,
    share=Points,
    kinetic=False,
    pull=(0.0, 0.0),
    fock=None,
    add=0.0,
    twins=True,
    look=True,
    patient=True,
):
    """The self-consistent ground state on a grid of momenta.

    tol: electrostatic energy of the last change of the density (Hartree). log(step, energy, change of the density, products with H): called after
    every step. bands: how many at least; with a smearing more are added where the highest still holds electrons. before: the result for a similar
    crystal to start from (see carried), or the History of several; without it the free atoms. look: the states to start from may lack one whose
    symmetry none of them has, so look for it. patient: go on to the last round, also where nothing gets better any more. each: the Team that shares the work. share: makes the Points, here or in other processes. kinetic:
    also return the density of the kinetic energy, which functionals that need it use anyway. pull: energy of the attraction between the atoms
    that comes on top, and its forces. fock: for every momentum the vectors of a fixed exact exchange, add: a constant energy that goes with them.
    twins: compute with real numbers wherever that is possible. Returns a dictionary with the total energy and its parts, the bands [k, band], the
    momenta, the density, and the potentials V(G) and W(G) (see Momentum.set). 'rho' is the density as the cycle has it, see Energy. In a magnet all
    momenta stand there twice, first for the electrons with spin up, then for those with spin down, and V and W have a row for each direction."""
    c = crystal
    k, w = (np.concatenate([x] * c.spins) for x in c.kpoints(size, shift))
    points = share(c, k, each=each, twins=twins, room=kept(c, len(k)))
    energy = Energy(c, functional, each)
    more = {'width': width, 'smearing': smearing, 'bands': bands, 'tol': tol, 'fock': fock, 'look': look}
    s = Cycle(c, k, w, points, energy, **more)
    s.start(before, kinetic or energy.functional.tau)
    errors = []
    for step in range(1, rounds + 1):
        if not s.solve():
            continue
        s.respond()
        if log:  # the old density is enough for this energy
            log(step, s.total(s.rho, s.held, s.now.parts)[0] + pull[0] + add, s.error, sum(s.products))
        errors.append(s.error)
        if s.settled() or (s.error > tol and not patient and stale(errors)):
            break
        s.forward()
    onwards, after = s.next(), s.potentials(s.new, s.new_held)
    total, single = s.total(s.new, s.new_held, after.parts)
    starts = points.every(waves_of)
    return {
        'energy': total + pull[0] + add,
        'parts': {
            'single': single,
            **after.parts,
            'ions': c.ewald,
            'smearing': s.smeared,
            'dispersion': pull[0],
        },
        'pull': pull[1],
        'bands': s.e,
        'occupations': s.f,
        'fermi': s.level,
        'k': k,
        'weights': w,
        'V': after.V,
        'V_used': s.now.V,
        'W': after.W,
        'U': after.U,
        'shells': s.new_held,
        'fock': fock,
        'rho': s.new,
        'density': s.new[: c.spins].sum(axis=0),
        'kinetic': s.new[c.spins :].sum(axis=0) if s.kinetic else None,
        'next': onwards,
        'pairs': s.mix.pairs(),
        'energy_of': energy,
        'steps': step,
        'converged': s.error < tol,
        'states': [x[:, : s.bands] for x in starts],
        'starts': starts,
        'points': points,
        'waves': [p.m for p in points],
        'crystal': c,
    }
