"""Bands at any momentum from a few exact solutions: the reduced-basis method.

The states change smoothly with the momentum k. Solutions at some tens of momenta therefore span, to any accuracy that one asks for, the solutions at
all others. In that small space (100 to 200 functions instead of thousands of plane waves) the Hamiltonian is a small matrix whose dependence on k is
known exactly for the kinetic part, and is a polynomial for the projectors, which are the Fourier transform of something that fits into a small sphere.

The momenta are chosen one by one where the error is largest. It is estimated from the residual H u - e u of the full Hamiltonian, so nothing that the
basis cannot describe stays hidden. By symmetry only one wedge of the Brillouin zone is needed."""

import itertools

import numpy as np
import scipy.fft
import scipy.linalg

from .crystal import HARTREE
from .pseudo import harmonics
from .scf import Momentum, lowest

LOSS = 1e-5  # singular values below this share of a state are left out
PARTS = 1e-6  # error of the polynomials of the projectors (relative)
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


def powers(k, n):
    """All products kx^a ky^b kz^c with a + b + c <= n, [momentum, product], and their slopes [direction, momentum, product]."""
    sets = [(a, b, c) for a in range(n + 1) for b in range(n + 1 - a) for c in range(n + 1 - a - b)]
    a = np.array(sets)
    x = np.ones((n + 2, *k.shape))
    for i in range(1, n + 1):
        x[i] = x[i - 1] * k
    each = [x[a[:, d], :, d].T for d in range(3)]
    slopes = []
    for d in range(3):
        y = a[:, d] * x[np.maximum(a[:, d] - 1, 0), :, d].T
        slopes.append(y * each[(d + 1) % 3] * each[(d + 2) % 3])
    return each[0] * each[1] * each[2], np.array(slopes)


def rim(waves, kinetic, cutoff, e, y):
    """Energies without the plane waves beyond the cutoff, as every plane-wave program defines them: what those waves contribute in second order is
    taken away. waves: [plane wave, function] of the basis for the waves that may be beyond it, kinetic: their energies at this momentum. e, y:
    energies and coefficients of some states."""
    out = kinetic > cutoff
    u = waves[out] @ y
    M = u.conj().T @ (kinetic[out, None] * u)
    S = u.conj().T @ u
    M -= S * (e[:, None] + e) / 2
    M.flat[:: len(e) + 1] += e
    return np.linalg.eigvalsh(M)


class Reduced:
    """The Hamiltonian of a crystal with the potential V(G), in a basis of its own states.

    bands: how many are wanted. tol: the largest error of an energy that is accepted (Hartree), as estimate() measures it. points: the momenta at
    which it is measured, else a mesh of `mesh` along each direction. most: momenta to solve exactly. log: gets a line of text after each. each:
    works like map, cores: how many calls of it run at the same time.

    For a crystal that is one of several shapes of the same cell: waves, the plane waves of all shapes, and start, a basis that is already good for
    another shape. solve() is not available then, but matrices() is."""

    def __init__(
        self,
        crystal,
        V,
        bands,
        tol=2e-5,
        mesh=8,
        most=80,
        log=None,
        points=None,
        waves=None,
        start=None,
        each=map,
        cores=1,
    ):
        self.crystal, self.V, self.bands, self.tol = crystal, V, bands, tol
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
        self.home.set(V, matrix=False)
        self.m = self.home.m
        self.G = self.m @ c.reciprocal
        common = {tuple(x) for x in m[inside[1]]}
        self.outer = np.array([tuple(x) not in common for x in self.m])
        self.real = c.real_matrix
        self.basis = np.zeros((len(self.m), 0), float if self.real else complex)
        self.chosen = []
        self._projector_setup()
        # the centre and the farthest corner are certain to be needed; then always the one with the largest error
        if start is None:
            self.add(points[np.argmin(size)])
            self.add(points[np.argmax(size)])
        else:
            self.grow(start)
        error = np.full(len(points), np.inf)
        while True:
            self.local = self.home.potential(self.basis)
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
            self.add(points[i])
        self.error = float(error[i])
        if waves is None:
            self.finish()

    # ---- building
    def add(self, k):
        """Solves at k and takes the new directions into the basis."""
        c = self.crystal
        p = Momentum(c, k, self.m)
        p.set(self.V)
        n = self.bands + 2
        start = np.linalg.qr(self.basis @ self.small(k, n)[1])[0] if self.basis.shape[1] >= n else None
        full = lowest(p, n, start, tol=1e-5)[1]
        for _ in range(2):
            full -= self.basis @ (self.basis.conj().T @ full)
        u, s, _ = scipy.linalg.svd(full, full_matrices=False)
        self.chosen.append(np.array(k))
        self.grow(u[:, s > LOSS * 10])

    def grow(self, new):
        """Takes functions into the basis that are orthogonal to it."""
        old = self.basis.shape[1]
        self.basis = np.hstack([self.basis, new])
        w = self.home.potential(new)
        if old == 0:
            self.potential_small = new.conj().T @ w
        else:
            side = self.basis[:, :old].conj().T @ w
            self.potential_small = np.block([[self.potential_small, side], [side.conj().T, new.conj().T @ w]])
        self.kinetic = [
            (self.basis.conj().T * x) @ self.basis for x in (*self.G.T, (self.G**2).sum(axis=1) / 2)
        ]

    def _projector_setup(self):
        """The projectors of the atoms without the factor exp(-ikx), which cancels."""
        c = self.crystal
        self.D, self.sets = [], []
        for key, p in c.species.items():
            for l in sorted(set(p.l)):
                mine = [i for i, l_ in enumerate(p.l) if l_ == l]
                self.sets.append((key, l, mine, p.D[np.ix_(mine, mine)]))
        self.phase = {
            k: np.exp(-2j * np.pi * self.m @ c.places[[id(p) == k for p in c.kinds]].T) for k in c.species
        }

    def projectors(self, k):
        """[plane wave, projector] at the momentum k (fractions), and the strengths."""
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
        if not columns:
            return np.zeros((len(self.m), 0), self.basis.dtype), np.zeros((0, 0))
        B, D = np.hstack(columns), scipy.linalg.block_diag(*blocks)
        if self.real:
            B, D = np.hstack([B.real, B.imag]), scipy.linalg.block_diag(D, D)
        return B, D

    def matrix(self, k):
        """The Hamiltonian at k in the basis, with exact projectors."""
        x = np.asarray(k) @ self.crystal.reciprocal
        B, D = self.projectors(k)
        b = self.basis.conj().T @ B
        H = (
            self.potential_small
            + self.kinetic[3]
            + sum(a * y for a, y in zip(x, self.kinetic))
            + (b @ D) @ b.conj().T
        )
        H.flat[:: len(H) + 1] += x @ x / 2
        return H

    def matrices(self, k, basis, each=map):
        """matrix() at all momenta k in another basis for the same plane waves."""
        self.basis = np.zeros((len(self.m), 0), basis.dtype)
        self.grow(basis)
        return np.array(list(each(self.matrix, k)))

    def small(self, k, n=None):
        """The n lowest (energies, coefficients) at k in the basis."""
        H = self.matrix(k)
        n = min(n or self.bands, len(H))
        return scipy.linalg.eigh(H, subset_by_index=(0, n - 1), driver='evr')

    def estimate(self, k):
        """How far the wanted bands at k can still sink: sum |H u - e u|^2 / (H - e) with the full Hamiltonian, to second order (Hartree)."""
        c = self.crystal
        if any(np.abs(k - x).max() < 1e-9 for x in self.chosen):
            return 0.0
        e, y = self.small(k)
        u = self.basis @ y
        B, D = self.projectors(k)
        q2 = ((self.G + k @ c.reciprocal) ** 2).sum(axis=1) / 2
        r = self.local @ y + q2[:, None] * u + B @ (D @ (B.conj().T @ u)) - u * e
        return float((np.abs(r) ** 2 / np.maximum(q2[:, None] + self.V[0].real - e, SOFT)).sum(axis=0).max())

    # ---- using
    def finish(self):
        """Replaces the projectors in the basis by polynomials in k."""
        c = self.crystal
        random = np.random.default_rng(1)
        k, y = [np.array(x) @ c.reciprocal for x in self.chosen], []
        test = len(k)
        back = np.linalg.inv(c.reciprocal)
        for degree in range(4, 12):
            count = (degree + 1) * (degree + 2) * (degree + 3) // 6
            new = self.wedge(random.random((int(1.4 * count) + 10 + test - len(k), 3))) @ c.reciprocal
            k += list(
                new * random.uniform(0.95, 1.03, len(new))[:, None]
            )  # a little beyond the wedge, so that its rim is safe too
            for x in k[len(y) :]:
                B, self.D_small = self.projectors(x @ back)
                y.append((self.basis.conj().T @ B).ravel())
            x, values = powers(np.array(k) / self.radius, degree)[0], np.array(y)
            fit = np.linalg.lstsq(x[test:], values[test:], rcond=1e-13)[0]
            miss = (
                np.abs(x[:test] @ fit - values[:test]).max() / max(np.abs(values).max(), 1e-12)
                if values.size
                else 0.0
            )
            if miss < PARTS:
                break
        self.degree, self.miss, self.fit = degree, float(miss), fit
        self.basis_outer, self.G_outer = self.basis[self.outer], self.G[self.outer]
        self.shape = (self.basis.shape[1], self.D_small.shape[0])

    def solve(self, k, slopes=False, common=False, fold=True):
        """Bands [momentum, band] (Hartree) at the momenta k (fractions, anywhere).

        slopes: also dE/dk [momentum, band, direction] at the image of k in the wedge. common: with the same plane waves for every momentum. That is
        smooth in k, for derivatives; without it the energies are those of a calculation at each momentum. fold: False if the momenta are already in
        the wedge, or so close to it that they need not be moved there."""
        c = self.crystal
        k = (self.wedge(k) if fold else np.atleast_2d(k)) @ c.reciprocal
        n, more = self.bands, min(self.bands + 2, self.basis.shape[1])
        E = np.empty((len(k), n))
        v = np.empty((len(k), n, 3)) if slopes else None
        H0 = self.potential_small + self.kinetic[3]
        K = np.array(self.kinetic[:3])
        for i in range(0, len(k), 64):
            q = k[i : i + 64]
            x, dx = powers(q / self.radius, self.degree)
            b = (x @ self.fit).reshape(-1, *self.shape)
            H = H0 + np.tensordot(q, K, axes=1) + (b @ self.D_small) @ b.conj().swapaxes(1, 2)
            for j, h in enumerate(H):
                h.flat[:: len(h) + 1] += q[j] @ q[j] / 2
                e, y = scipy.linalg.eigh(
                    h, subset_by_index=(0, more - 1), driver='evr', check_finite=False, overwrite_a=True
                )
                if not common:
                    e_ = rim(self.basis_outer, ((self.G_outer + q[j]) ** 2).sum(axis=1) / 2, c.cutoff, e, y)
                E[i + j] = e[:n] if common else e_[:n]
                if slopes:
                    y = y[:, :n]
                    left = self.D_small @ (b[j].conj().T @ y)
                    for d in range(3):
                        db = (dx[d][j] @ self.fit).reshape(self.shape) / self.radius
                        v[i + j, :, d] = (
                            q[j, d]
                            + np.einsum('aj,aj->j', y.conj(), K[d] @ y).real
                            + 2 * np.einsum('pj,pj->j', (db.conj().T @ y).conj(), left).real
                        )
        return (E, v) if slopes else E
