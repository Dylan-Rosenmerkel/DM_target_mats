"""Bands at any momentum from a few exact solutions: the reduced-basis method.

The states change smoothly with the momentum k. Solutions at some tens of momenta therefore span, to any accuracy that one asks for, the solutions at
all others. In that small space (100 to 200 functions instead of thousands of plane waves) the Hamiltonian is a small matrix whose dependence on k is
known exactly for the kinetic part, and is a polynomial for the projectors, which are the Fourier transform of something that fits into a small sphere.

The momenta are chosen one by one where the error is largest. It is estimated from the residual H u - e u of the full Hamiltonian, so nothing that the
basis cannot describe stays hidden. By symmetry only one wedge of the Brillouin zone is needed."""

import itertools
from functools import partial

import numpy as np
import scipy.linalg

from .crystal import HARTREE
from .hubbard import Anywhere
from .lapack import lowest_eigenpairs
from .polynomials import powers, terms
from .projectors import assembled, halves, joined, onto, out_of
from .pseudo import harmonics
from .scf import Momentum, lowest

TOGETHER = 16  # momenta for which solve() mixes its matrices in one go
LOSS = 1e-5  # singular values below this share of a state are left out
FIRST = 4  # momenta to start with
FAR = 20  # as long as the error is this many times what is allowed, two momenta are added at a time
PARTS = 1e-6  # error of the polynomials of the projectors (relative)
USED = 24  # momenta whose states tell which functions of the basis matter most
SOFT = 0.2  # Hartree: smallest distance to the states outside the basis that the error estimate assumes


class Wedge:
    """Folds momenta into one wedge of the Brillouin zone."""

    def __init__(self, crystal):
        self.reciprocal = crystal.reciprocal
        turns = {tuple((s * R).ravel()) for R in crystal.rotations for s in (1, -1)}
        self.turns = np.array(sorted(turns)).reshape(-1, 3, 3)
        self.near = np.array(list(itertools.product((-1, 0, 1), repeat=3)))
        x = np.array([1.0, 0.61803, 0.27202])
        self.axis = x / np.linalg.norm(x)

    def __call__(self, k, turns=False):
        """The image of every momentum (fractions, [n, 3]) in the wedge. On the rim of the zone several images are equally short: all of them count.
        turns: also the matrices that lead there, image = k @ turn + whole numbers."""
        k = np.atleast_2d(k)
        out, how = np.empty_like(k, dtype=float), np.empty((len(k), 3, 3), int)
        for i in range(0, len(k), 128):
            image = np.einsum('nj,rji->nri', k[i : i + 128], self.turns)
            image = (image - np.rint(image))[:, :, None] + self.near
            image = image.reshape(len(image), -1, 3)
            x = image @ self.reciprocal
            size = (x**2).sum(axis=-1)
            along = np.where(size < size.min(axis=1)[:, None] + 1e-7, np.round(x @ self.axis, 8), -np.inf)
            best = np.argmax(along, axis=1)
            out[i : i + 128] = image[np.arange(len(image)), best]
            how[i : i + 128] = self.turns[best // len(self.near)]
        return (out, how) if turns else out


class Hermitian:
    """sum_p x_p M_p for Hermitian matrices M [term, function, function] and many x at a time, which is far faster than one after the other. Only the
    lower triangles are kept."""

    def __init__(self, M):
        self.size, self.kind = M.shape[-1], M.dtype
        self.low = np.tril_indices(self.size)
        self.parts = np.ascontiguousarray(M[(slice(None), *self.low)]).view(float)

    def __call__(self, x):
        """[..., function, function] for x [..., term]."""
        low = (x.reshape(-1, x.shape[-1]) @ self.parts).view(self.kind)
        out = np.empty((len(low), self.size, self.size), self.kind)
        out[:, self.low[1], self.low[0]] = low.conj()
        out[(slice(None), *self.low)] = low
        return out.reshape(*x.shape[:-1], self.size, self.size)


def _mixed(x, y):
    """x y for a real matrix x, without turning it into a complex one."""
    return (x @ y.view(float)).view(y.dtype) if np.iscomplexobj(y) else x @ y


def _inner(x, y):
    """The real part of <x|y> for every column."""
    return np.einsum('aj,aj->j', x.conj(), y).real


def rim(waves, kinetic, cutoff, e, y, stiff=1.0):
    """Energies without the plane waves beyond the cutoff, as every plane-wave program defines them: what those waves contribute in second order is
    taken away. waves: [plane wave, function] of the basis for the waves that may be beyond it, kinetic: their energies at this momentum. e, y:
    energies and coefficients of some states. stiff: 1 + the average of W."""
    out = kinetic > cutoff
    u = waves[out] @ y
    M = u.conj().T @ (stiff * kinetic[out, None] * u)
    S = u.conj().T @ u
    M -= S * (e[:, None] + e) / 2
    M.flat[:: len(e) + 1] += e
    return np.linalg.eigvalsh(M)


class Reduced:
    """The Hamiltonian of a crystal with the potential V(G), W(G) for the kinetic energy and U for shells (see Momentum.set), in a basis of its own states.

    bands: how many are wanted. tol: the largest error of an energy that is accepted (Hartree), as estimate() measures it. points: the momenta at
    which it is measured, else a mesh of `mesh` along each direction. most: momenta to solve exactly. log: gets a line of text after each. seeds:
    states that are known already, [(plane waves, states)]. each: works like map, cores: how many calls of it run at the same time.

    For a crystal that is one of several shapes of the same cell: waves, the plane waves of all shapes, and start, a basis that is already good for
    another shape. solve() is not available then, but matrices() is."""

    def __init__(
        self,
        crystal,
        V,
        bands,
        W=None,
        U=None,
        tol=2e-5,
        mesh=8,
        most=80,
        log=None,
        points=None,
        waves=None,
        start=None,
        seeds=(),
        each=map,
        cores=1,
    ):
        self.crystal, self.V, self.W, self.U, self.bands, self.tol = crystal, V, W, U, bands, tol
        self.wedge = Wedge(crystal)
        if points is None:
            grid = np.stack(np.meshgrid(*[np.arange(mesh) / mesh] * 3, indexing='ij'), -1).reshape(-1, 3)
            points = np.unique(np.round(self.wedge(grid), 9), axis=0)
        size = np.linalg.norm(points @ crystal.reciprocal, axis=1)
        self.radius = size.max() * 1.02
        c = crystal
        # one set of plane waves for all momenta, so that everything is smooth in k; rim() deals with those that single momenta do not have
        m = c.m if waves is None else waves
        inside = np.zeros((2, len(m)), bool)
        inside[1] = True
        for k in points:
            mine = (((m + k) @ c.reciprocal) ** 2).sum(axis=1) <= 2 * c.cutoff
            inside[0] |= mine
            inside[1] &= mine
        self.home = Momentum(c, np.zeros(3), m[inside[0]] if waves is None else m)
        self.home.set(V, W, shells=U)
        self.m = self.home.m
        self.parts, self.stiff = self.home.parts, 1.0 if W is None else 1 + W[0].real
        self.G = self.m @ c.reciprocal
        # for every coefficient of a state, also those with spin down: the three directions and G^2 / 2
        self.wide = np.tile(np.column_stack([self.G, (self.G**2).sum(axis=1) / 2]), (self.parts, 1))
        common = {tuple(x) for x in m[inside[1]]}
        self.outer = np.tile([tuple(x) not in common for x in self.m], self.parts)
        self.real = c.real_matrix
        self.each, self.cores, self.chosen = each, cores, []
        self.fock = self.long = None
        self.fock_miss = 0.0  # Hartree: error of the bands by the exact exchange, if somebody has looked
        self._empty(float if self.real else complex)
        self._projector_setup()
        if start is not None:
            self.grow(start)
        for m, x in seeds:
            self._extend(self._on_waves(m, x))
        # a few momenta far from each other are certain to be needed; then always the ones with the largest errors
        if start is None:
            self.add(points[self.apart(points @ c.reciprocal, -size, FIRST)])
        error = np.full(len(points), np.inf)
        while True:
            fresh = np.zeros(len(points), bool)
            while True:  # errors only shrink as the basis grows: an old value that is below the best new one need not be looked at again
                order = np.argsort(-error, kind='stable')
                i = int(order[0])
                if fresh[i]:
                    break
                next_ = [j for j in order[: 2 * cores] if not fresh[j]][:cores]
                error[next_], fresh[next_] = list(each(self.estimate, points[next_])), True
            if log:
                log(
                    f'{len(self.chosen):3d} momenta, {self.basis.shape[1]:4d} functions, largest error {error[i] * HARTREE * 1e3:.2f} meV'
                )
            if error[i] < tol or len(self.chosen) >= min(most, len(points)):
                break
            large = np.flatnonzero(error > max(FAR * tol, error[i] / 10)) if error[i] > FAR * tol else [i]
            self.add(points[large][self.apart(points[large] @ c.reciprocal, error[large], 2)])
        self.error = float(error[i])
        if waves is None:
            self.finish()

    # ---- building
    @staticmethod
    def apart(q, value, n):
        """Numbers of n of the points q: the one with the highest value, and then always the one farthest from those before."""
        chosen = [int(np.argmax(value))]
        while len(chosen) < min(n, len(q)):
            far = np.linalg.norm(q[:, None] - q[chosen], axis=2).min(axis=1)
            chosen.append(int(np.argmax(far)))
        return chosen

    def add(self, k):
        """Solves at the momenta k, all at the same time, and takes the new directions into the basis."""
        n = self.bands + 2

        def solve(x):
            p = Momentum(self.crystal, x, self.m)
            p.set(self.V, self.W, shells=self.U)
            start = np.linalg.qr(self.basis @ self.small(x, n)[1])[0] if self.basis.shape[1] >= n else None
            return lowest(p, n, start, tol=1e-5)[1][:, :n]

        for x, full in zip(k, list(self.each(solve, k))):
            self.chosen.append(np.array(x))
            self._extend(full)

    def _on_waves(self, m, x):
        """States [spin and wave, state] with the plane waves m on those of this basis."""
        c = self.crystal
        mine, where = c.index(self.m), np.full(len(c.m), -1)
        where[mine[mine >= 0]] = np.flatnonzero(mine >= 0)
        to = where[c.index(m)]
        count, x = x.shape[1], halves(x, len(m))
        y = np.zeros((len(self.m), x.shape[1]), self.basis.dtype, order='F')
        y[to[to >= 0]] = x[to >= 0]
        return joined(y, count)

    def _extend(self, x):
        """Takes those directions of the states x into the basis that it does not have."""
        for _ in range(2):
            x = x - self.basis @ (self.basis.conj().T @ x)
        u, s, _ = np.linalg.svd(x, full_matrices=False)
        self.grow(u[:, s > LOSS * 10])

    def _empty(self, kind):
        """A basis without functions."""
        self.basis = self.local = np.zeros((self.home.dimension, 0), kind)
        self.flows = [self.basis] * 4
        self.potential_small = np.zeros((0, 0), kind)
        self.kinetic = [np.zeros((0, 0), kind)] * (4 if self.W is None else 5)

    def grow(self, new):
        """Takes functions into the basis that are orthogonal to it.

        kinetic holds the matrices that the Cartesian momentum k is multiplied with: k_x, k_y, k_z, 1 and, if the functional acts on the kinetic
        energy, k^2 for the part that W adds to k^2 / 2. flows are the products of W with the slopes of the functions and with the functions."""
        if not new.shape[1]:
            return
        old, home = self.basis, self.home

        def times(grid, x):
            """The product with a function on the grid."""
            parts = np.array_split(x, max(1, min(self.cores, x.shape[1] // 2)), axis=1)
            split = [halves(p, len(self.m)) for p in parts]
            done = list(self.each(lambda y: home._on_grid(y, grid, False), split))
            return np.hstack([joined(y, p.shape[1]) for y, p in zip(done, parts)])

        w = times(home.grid, new)
        self.basis, self.local = np.hstack([old, new]), np.hstack([self.local, w])
        G = self.wide.T[:, :, None]
        operators = [x * new for x in G]
        if self.W is not None:
            f = [times(home.flow, x) for x in (*operators[:3], new)]
            self.flows = [np.hstack(x) for x in zip(self.flows, f)]
            operators[3] = operators[3] + sum(g * x for g, x in zip(G, f[:3])) / 2
            operators[:3] = [o + (g * f[3] + x) / 2 for o, g, x in zip(operators, G, f[:3])]
            operators.append(f[3] / 2)

        def bordered(small, x):
            """The matrix <basis|x|basis> from the one of the old basis and x times the new functions."""
            side = old.conj().T @ x
            return np.block([[small, side], [side.conj().T, new.conj().T @ x]])

        self.potential_small = bordered(self.potential_small, w)
        self.kinetic = list(self.each(bordered, self.kinetic, operators))

    def _projector_setup(self):
        """The projectors of the atoms without the factor exp(-ikx), which cancels."""
        c = self.crystal
        self.sets = []
        for key, p in c.species.items():
            for l in sorted(set(p.l)):
                mine = [i for i, l_ in enumerate(p.l) if l_ == l]
                self.sets.append((key, l, mine, p.strengths(l, c.spinor)))
        self.phase = {
            k: np.exp(-2j * np.pi * self.m @ c.places[[id(p) == k for p in c.kinds]].T) for k in c.species
        }

    def projectors(self, k, shells=True):
        """[plane wave, projector] at the momentum k (fractions), and the strengths. shells: with the orbitals that have a Hubbard U."""
        c = self.crystal
        q = self.G + np.asarray(k) @ c.reciprocal
        size = np.linalg.norm(q, axis=1)
        columns, blocks = [], []
        for key, l, mine, D in self.sets:
            p = c.species[key]
            f = np.array([p.projector(i, size) for i in mine]) * (4 * np.pi / np.sqrt(c.volume))
            Y = harmonics(l, q)
            for atom in range(self.phase[key].shape[1]):
                shape = (-1j) ** l * self.phase[key][:, atom]
                for y in Y:
                    columns.append((f * y * shape).T)
                blocks.append(D)
        if c.shells and shells:
            columns.append(c.shells.projectors(self.m, q, places=False))
            blocks += self.U
        if not columns:
            return np.zeros((len(self.m), 0), self.basis.dtype), np.zeros((0, 0))
        B, D = np.hstack(columns), assembled(blocks, c.spinor)
        if self.real:
            B, D = np.hstack([B.real, B.imag]), scipy.linalg.block_diag(D, D)
        return B, D

    def matrix(self, k):
        """The Hamiltonian at k in the basis, with exact projectors."""
        x = np.asarray(k) @ self.crystal.reciprocal
        B, D = self.projectors(k)
        b = onto(B, self.basis).conj().T
        H = (
            self.potential_small
            + self.kinetic[3]
            + sum(a * y for a, y in zip(x, self.kinetic))
            + (b @ D) @ b.conj().T
        )
        if self.W is not None:
            H = H + (x @ x) * self.kinetic[4]
        if self.fock is not None:
            H = H + self._exchanged(x)
        H.flat[:: len(H) + 1] += x @ x / 2
        return H

    def express(self, basis):
        """From now on matrix() is the one in another basis for the same plane waves."""
        self._empty(basis.dtype)
        self.grow(basis)

    def small(self, k, n=None):
        """The n lowest (energies, coefficients) at k in the basis."""
        H = self.matrix(k)
        n = min(n or self.bands, len(H))
        return lowest_eigenpairs(H, n)

    def estimate(self, k):
        """How far the wanted bands at k can still sink: sum |H u - e u|^2 / (H - e) with the full Hamiltonian, to second order (Hartree)."""
        c = self.crystal
        if any(np.abs(k - x).max() < 1e-9 for x in self.chosen):
            return 0.0
        e, y = self.small(k)
        u = self.basis @ y
        B, D = self.projectors(k)
        q = self.wide[:, :3] + k @ c.reciprocal
        q2 = (q**2).sum(axis=1)[:, None] / 2
        r = self.local @ y + q2 * u + out_of(B, D @ onto(B, u)) - u * e
        if self.W is not None:
            still = self.flows[3] @ y
            for g, x, f in zip(q.T, k @ c.reciprocal, self.flows):
                r += (g / 2)[:, None] * (f @ y + x * still)
        return float((np.abs(r) ** 2 / np.maximum(q2 + self.V[0].real - e, SOFT)).sum(axis=0).max())

    def exchange(self, fock, degree=8, **more):
        """Adds the exact exchange of an exchange.Exchange for all momenta, see anywhere.between()."""
        c, count = self.crystal, len(terms(degree))
        random = np.random.default_rng(2)
        # as many on an even mesh, with the corners and edges of the wedge, as anywhere inside
        mesh = next(k for n in range(4, 100, 2) if len(k := c.kpoints((n, n, n))[0]) >= count)
        k = np.concatenate([self.wedge(mesh), self.wedge(random.random((count, 3)))]) @ c.reciprocal
        k = random.permutation(k * random.uniform(0.97, 1.03, len(k))[:, None])
        # the wanted states without the exchange are close to those with it, and tell which mixtures of the functions matter
        weight = 0
        for _, y in self.each(self.small, self.wedge(random.random((USED, 3)))):
            weight = weight + y @ y.conj().T / USED
        share, turn = np.linalg.eigh(weight)
        weights = turn * np.sqrt(np.maximum(share, 0) + 1e-5)
        self.fock_degree = degree
        M, self.long = fock.between(self.basis, self.m, k, self.radius, degree, weights, **more)
        self.fock = Hermitian(M)

    def _exchanged(self, x):
        """The exact exchange in the basis at the momentum x (Cartesian)."""
        V = self.fock(powers(x[None] / self.radius, self.fock_degree)[0][0])
        return V if self.long is None else V + self.long.matrix(x)

    def exchange_of(self, k, m, x):
        """<x|V|x> of the exact exchange for states x [spin and wave, state] with the plane waves m at the momentum k (fractions, in the wedge)."""
        y = self.basis.conj().T @ self._on_waves(m, x)
        return _inner(y, self._exchanged(k @ self.crystal.reciprocal) @ y)

    # ---- using
    def finish(self):
        """Replaces the projectors in the basis by polynomials in k."""
        c = self.crystal
        random = np.random.default_rng(1)
        k, y = [np.array(x) @ c.reciprocal for x in self.chosen], []
        test = len(k)
        back = np.linalg.inv(c.reciprocal)
        # combinations of the projectors with one strength each. With spin-orbit coupling half of them have none and drop out
        strength, turn = np.linalg.eigh(self.projectors(k[0] @ back, shells=False)[1])
        felt = np.abs(strength) > 1e-10 * np.abs(strength).max(initial=0)
        self.strength, turn = strength[felt], turn[:, felt]

        def exact(x):
            return onto(self.projectors(x @ back, shells=False)[0], self.basis).conj().T @ turn

        for degree in range(4, 12):
            count = (degree + 1) * (degree + 2) * (degree + 3) // 6
            new = self.wedge(random.random((int(1.4 * count) + 10 + test - len(k), 3))) @ c.reciprocal
            k += list(
                new * random.uniform(0.95, 1.03, len(new))[:, None]
            )  # a little beyond the wedge, so that its rim is safe too
            y += [b.ravel() for b in self.each(exact, k[len(y) :])]
            x, values = powers(np.array(k) / self.radius, degree)[0], np.array(y)
            fit = np.linalg.pinv(x[test:], rcond=1e-13) @ values[test:]
            miss = (
                np.abs(x[:test] @ fit - values[:test]).max() / max(np.abs(values).max(), 1e-12)
                if values.size
                else 0.0
            )
            if miss < PARTS:
                break
        self.degree, self.miss, self.fit = degree, float(miss), fit
        self.basis_outer, self.G_outer = self.basis[self.outer], self.wide[self.outer, :3]
        self.shape = (self.basis.shape[1], len(self.strength))
        if c.shells:

            def draw(n):
                return (self.wedge(random.random((n, 3))) @ c.reciprocal) * random.uniform(0.95, 1.03, (n, 1))

            self.shells = Anywhere(c.shells, self.m, self.basis, self.radius, draw, self.each)
            self.shells_D = assembled(self.U, c.spinor)

    def _at(self, k, slopes):
        """For every momentum k (Cartesian) the Hamiltonian, and with slopes a function that turns states y [function, state] into dH/dk y [direction,
        function, state]."""
        c = self.crystal
        H0 = self.potential_small + self.kinetic[3]

        def terms_at(some, degree):
            """The powers [value and slopes, momentum, term] at some momenta."""
            x, dx = powers(some / self.radius, degree)
            return np.array([x, *dx / self.radius]) if slopes else x[None]

        for i, q in enumerate(k):
            j = i % TOGETHER
            if j == 0:
                some = k[i : i + TOGETHER]
                x = terms_at(some, self.degree)
                fock = None if self.fock is None else self.fock(terms_at(some, self.fock_degree))
                if c.shells:
                    P = self.shells(some)
                    dP = self.shells.slopes(some) if slopes else None
            b, *db = _mixed(x[:, j], self.fit).reshape(-1, *self.shape)
            H = H0 + (b * self.strength) @ b.conj().T
            if c.shells:
                held = (P[j] @ self.shells_D) @ P[j].conj().T
                H += held.real if self.real else held
            for a, y in zip(q, self.kinetic):
                H += a * y
            H.flat[:: len(H) + 1] += q @ q / 2
            if self.W is not None:
                H += (q @ q) * self.kinetic[4]
            if fock is not None:
                H += fock[0, j]
            if self.long is not None:
                H += self.long.matrix(q)

            more = {}
            if slopes and c.shells:
                more['shell'] = P[j], dP[:, j]
            if slopes and fock is not None:
                more['fock'] = fock[1:, j]
            yield H, partial(self._push, q, b, db, **more)

    def _push(self, q, b, db, y, shell=None, fock=None):
        """dH/dk y [direction, function, state] at the momentum q. b, db: the projectors in the basis and their slopes; shell: the same of the orbitals
        that have a Hubbard U; fock: the slopes of the exact exchange."""

        def held(P, dP, D):
            """The slope of P D P^+."""
            return dP @ (D @ (P.conj().T @ y)) + P @ (D @ (dP.conj().T @ y))

        out = np.array([a * y + K @ y for a, K in zip(q, self.kinetic)])
        for d in range(3):
            out[d] += held(b, db[d], np.diag(self.strength))
            if shell:
                f = held(shell[0], shell[1][d], self.shells_D)
                out[d] += f.real if self.real else f
            if fock is not None:
                out[d] += fock[d] @ y
        if self.long is not None:
            out += self.long.slopes(q, y)
        if self.W is not None:
            out += 2 * q[:, None, None] * (self.kinetic[4] @ y)
        return out

    def _energies(self, e, y, k):
        """Energies without the plane waves that a calculation at the momentum k (Cartesian) would not have."""
        kinetic = ((self.G_outer + k) ** 2).sum(axis=1) / 2
        return rim(self.basis_outer, kinetic, self.crystal.cutoff, e, y, self.stiff)

    def solve(self, k, slopes=False, common=False, fold=True, n=None):
        """Bands [momentum, band] (Hartree) at the momenta k (fractions, anywhere).

        slopes: also dE/dk [momentum, band, direction] at the image of k in the wedge. common: with the same plane waves for every momentum. That is
        smooth in k, for derivatives; without it the energies are those of a calculation at each momentum. fold: False if the momenta are already in
        the wedge, or so close to it that they need not be moved there. n: number of bands, all by default."""
        n = n or self.bands
        k = (self.wedge(k) if fold else np.atleast_2d(k)) @ self.crystal.reciprocal
        E = np.empty((len(k), n))
        v = np.empty((len(k), n, 3)) if slopes else None
        for i, (H, push) in enumerate(self._at(k, slopes)):
            e, y = lowest_eigenpairs(H, min(n + 2, len(H)))
            E[i] = (e if common else self._energies(e, y, k[i]))[:n]
            if slopes:
                y = y[:, :n]
                v[i] = np.array([_inner(y, f) for f in push(y)]).T
        return (E, v) if slopes else E

    def states(self, k, n=None):
        """For every momentum k (fractions, in the wedge): the energies of the n lowest states as solve() gives them, those that belong to H and dH/dk
        in the basis, the coefficients y [function, state], and dH/dk y [direction, function, state]."""
        k = np.atleast_2d(k) @ self.crystal.reciprocal
        for q, (H, push) in zip(k, self._at(k, True)):
            e, y = lowest_eigenpairs(H, min(n or self.bands, len(H)))
            yield self._energies(e, y, q), e, y, push(y)
