"""The Hubbard U of Dudarev and others (1998) for electrons that stay on their atom, such as those in d and f shells:

    E = sum over the shells  U/2 sum_spin Tr(n - n^2) ,    n_mm' = sum f <psi|m'><m|psi> .

It is zero when every orbital of the shell is full or empty, and costs energy in between: gradient functionals share such electrons too evenly. The
orbitals m are those of the free atoms, from the pseudopotential files, made orthogonal to all others in the crystal in the way of Loewdin, which
moves them least. Quantum ESPRESSO calls them 'ortho-atomic'."""

import math

import numpy as np

from .polynomials import powers, terms
from .pseudo import harmonics, spin_turn

NEAR = 3.0  # plane waves with |G| below this multiple of the largest momentum are not left to the polynomials
LOOK = 12  # momenta at which the polynomials are tested
PARTS = 1e-5  # their largest error (relative)
STEP = 1e-3  # 1/bohr: for the derivatives by the momentum


class Shells:
    """The shells of a crystal that have a U.

    values: {element: (name of the shell such as '3D', U in Hartree)}. The occupations of all shells are one row of real numbers, so that they can be
    mixed with the density. split() gives the matrices [spin and orbital, spin and orbital] back; without spinors those of one spin, and in a magnet all
    of those for spin up and then all for spin down."""

    def __init__(self, crystal, values):
        self.crystal, self.values = crystal, values
        self.spins = 2 if crystal.spinor else 1
        self.columns = []  # of every atomic function: (atom, number of the orbital in the file, m)
        self.shells = []  # (atom, l, U, its columns)
        for atom, p in enumerate(crystal.kinds):
            name, U = values.get(p.element, ('', 0.0))
            names = [w[0] for w in p.orbitals]
            if U and name.upper() not in names:
                raise ValueError(
                    f'The pseudopotential of {p.element} has no orbital {name}. It has {", ".join(names) or "none"}.'
                )
            for i, (label, l, _, _) in enumerate(p.orbitals):
                if U and label == name.upper():
                    self.shells.append(
                        (atom, l, U, np.arange(len(self.columns), len(self.columns) + 2 * l + 1))
                    )
                self.columns += [(atom, i, m) for m in range(2 * l + 1)]
        self.mine = np.concatenate([s[3] for s in self.shells]) if self.shells else np.zeros(0, int)
        self.atoms = np.array([c[0] for c in self.columns])
        self.all = self.shells * crystal.spins  # in a magnet those with spin up, then those with spin down
        self.sizes = [self.spins * (2 * s[1] + 1) for s in self.all]
        self.length = sum(n * n for n in self.sizes) * (2 if crystal.spinor else 1)
        self.images = self._images()

    # ---- the numbers and the matrices
    def split(self, numbers):
        out, i = [], 0
        for n in self.sizes:
            if self.spins == 1:
                out.append(numbers[i : i + n * n].reshape(n, n))
                i += n * n
            else:
                out.append((numbers[i : i + n * n] + 1j * numbers[i + n * n : i + 2 * n * n]).reshape(n, n))
                i += 2 * n * n
        return out

    def joined(self, matrices):
        if self.spins == 1:
            return np.concatenate([x.real.ravel() for x in matrices])
        return np.concatenate([y.ravel() for x in matrices for y in (x.real, x.imag)])

    def free(self):
        """The occupations in the free atoms."""
        out, moments = [], self.crystal.moments
        for i, (atom, l, _, columns) in enumerate(self.all):
            count = self.crystal.kinds[atom].orbitals[self.columns[columns[0]][1]][2]
            if moments is not None:
                count += moments[atom] * (1 if i < len(self.shells) else -1)
            out.append(np.eye(self.spins * (2 * l + 1)) * np.clip(count / (4 * l + 2), 0.0, 1.0))
        return self.joined(out)

    def nothing(self):
        """Potentials without effect, for one direction of the spin."""
        return [np.zeros((n, n)) for n in self.sizes[: len(self.shells)]]

    def carried(self, numbers, before):
        """The occupations of another crystal with the same atoms as those of this one. Without spin-orbit coupling there both spins are alike."""
        if self.crystal.spinor and not before.spinor:
            return self.joined([np.kron(np.eye(2), x) for x in before.shells.split(numbers)])
        return numbers

    def weights(self):
        """The energy that a change of every number costs, for the mixing (Hartree)."""
        each = np.concatenate(
            [np.full(n * n * (2 if self.spins == 2 else 1), abs(s[2])) for n, s in zip(self.sizes, self.all)]
        )
        return each if self.spins == 1 else each / 2

    # ---- energy and potential
    def energy(self, numbers):
        """(energy, strengths of the projectors [spin and orbital, spin and orbital] of every shell)."""
        E, V = 0.0, []
        for n, (_, _, U, _) in zip(self.split(numbers), self.all):
            E += U / 2 * self.crystal.holds * (np.trace(n) - np.vdot(n, n)).real
            V.append(U * (np.eye(len(n)) / 2 - n))
        return E, V

    def inside(self, V, numbers):
        """The energy of the electrons in the potential."""
        return self.crystal.holds * sum(np.vdot(v, n).real for v, n in zip(V, self.split(numbers)))

    # ---- orbitals
    def functions(self, m, q, places=True):
        """The functions of all atoms [plane wave, function] for the plane waves m at the wave vectors q (1/bohr). places: with the phases of the
        whole momentum; else without the factor exp(-ikx), as in reduced.py."""
        c = self.crystal
        size = np.linalg.norm(q, axis=1)
        phases = np.exp(-2j * np.pi * (q @ np.linalg.inv(c.reciprocal) if places else m) @ c.places.T)
        done, out = {}, np.empty((len(m), len(self.columns)), complex, order='F')
        for j, (atom, i, n) in enumerate(self.columns):
            p = c.kinds[atom]
            if (id(p), i) not in done:
                l = p.orbitals[i][1]
                done[id(p), i] = (
                    4 * np.pi / math.sqrt(c.volume) * (-1j) ** l * p.orbital(i, size) * harmonics(l, q)
                )
            out[:, j] = done[id(p), i][n] * phases[:, atom]
        return out

    def projectors(self, m, q, places=True):
        """The orthogonal orbitals of the shells [plane wave, orbital]."""
        x = self.functions(m, q, places)
        return x @ _root(x.conj().T @ x)[0][:, self.mine]

    # ---- occupations
    def of_state(self, P, states, weights):
        """The contribution of the states of one momentum [spin and wave, state], not symmetrised. weights: electrons per state times the weight of the
        momentum; without spinors half of them have each spin, unless it is a magnet."""
        a = (P.conj().T @ states.reshape(len(P), -1, order='F')).reshape(
            self.spins * P.shape[1], -1, order='F'
        )
        a = a * np.sqrt(weights / self.crystal.holds)
        count, out, start = P.shape[1], [], 0
        for _, l, _, _ in self.shells:
            rows = np.concatenate(
                [np.arange(start, start + 2 * l + 1) + s * count for s in range(self.spins)]
            )
            out.append(a[rows] @ a[rows].conj().T)
            start += 2 * l + 1
        return out

    def _images(self):
        """For every symmetry: (the shell that each shell becomes, the matrices that turn its orbitals)."""
        c, out = self.crystal, []
        v = np.random.default_rng(0).normal(size=(40, 3))
        v /= np.linalg.norm(v, axis=1)[:, None]
        back = np.linalg.inv(c.cell)
        for R, t in zip(c.rotations, c.shifts):
            turn = c.cell.T @ R @ back.T  # Cartesian, on columns
            to, D = [], []
            for atom, l, _, _ in self.shells:
                x = R @ c.places[atom] + t
                apart = np.array([c.places[s[0]] - x for s in self.shells])
                far = np.abs(apart - np.rint(apart)).sum(axis=1)
                to.append(int(np.argmin(np.where([s[1] == l for s in self.shells], far, np.inf))))
                # Y_m(turn v) = sum_n d_mn Y_n(v)
                d = np.linalg.lstsq(harmonics(l, v).T, harmonics(l, v @ turn.T).T, rcond=None)[0].T
                D.append(np.kron(spin_turn(turn), d) if self.spins == 2 else d)
            out.append((to, D))
        return out

    def symmetrised(self, matrices):
        """The part of the occupations that every symmetry, and time running backwards, leave alone."""
        out = [np.zeros(x.shape, complex) for x in matrices]
        for to, D in self.images:
            for start in range(0, len(matrices), len(to)):
                for i, (j, d) in enumerate(zip(to, D), start):
                    out[start + j] += d @ matrices[i] @ d.conj().T
        out = [x / len(self.images) for x in out]
        if self.spins == 1:
            return self.joined([(x + x.conj()) / 2 for x in out])
        flip = [np.kron([[0, -1], [1, 0]], np.eye(len(x) // 2)) for x in out]
        return self.joined([(x + f @ x.conj() @ f.T) / 2 for x, f in zip(out, flip)])

    # ---- forces
    def slopes(self, point, states, weights, D):
        """dE/dx of the energy in the shells, [atom, direction], with the states held fixed. D: the strengths of all shells as one matrix."""
        q = (point.m + point.k) @ self.crystal.reciprocal
        x = self.functions(point.m, q)
        S, o, U = _root(x.conj().T @ x)
        psi = (states * np.sqrt(weights)).reshape(len(x), -1, order='F')
        a = x.conj().T @ psi
        p = S[self.mine] @ a
        count = len(self.mine)
        left = (D @ p.reshape(self.spins * count, -1, order='F')).reshape(count, -1, order='F')
        full = np.zeros_like(a)
        full[self.mine] = left
        out = np.zeros((len(self.crystal.kinds), 3))
        r = np.sqrt(o)
        for d in range(3):
            y = x * q[:, d, None]
            da, Q = 1j * (y.conj().T @ psi), 1j * (x.conj().T @ y)
            for atom in range(len(out)):
                here = self.atoms == atom
                dO = Q * (here[:, None].astype(float) - here)
                dS = U @ (-(U.conj().T @ dO @ U) / (np.outer(r, r) * np.add.outer(r, r))) @ U.conj().T
                out[atom, d] = 2 * np.vdot(full, dS @ a + S @ (da * here[:, None])).real
        return out


class Anywhere:
    """The orthogonal orbitals of the shells in a reduced basis, for any momentum.

    Orbitals of free atoms reach far, so that their transforms change quickly at small wave vectors, and no polynomial of the momentum follows them there.
    The few plane waves with small G are therefore summed as they are. The rest is smooth. Both hold for the overlaps of the orbitals with the
    functions of the basis and with each other; the orthogonal orbitals are made from the sums.

    m: the plane waves, basis: [spin and wave, function], radius: of the sphere that contains all momenta (1/bohr), draw(n): n random ones in it
    (Cartesian)."""

    def __init__(self, shells, m, basis, radius, draw, each=map):
        self.shells, self.radius = shells, radius
        size = np.linalg.norm(m @ shells.crystal.reciprocal, axis=1)
        near = size < NEAR * radius
        cut = basis.reshape(shells.spins, len(m), -1)
        self.near, self.low = m[near], cut[:, near].conj().transpose(0, 2, 1)
        self.count, far, high = basis.shape[1], m[~near], cut[:, ~near].conj().transpose(0, 2, 1)

        def smooth(k):
            x = shells.functions(far, far @ shells.crystal.reciprocal + k, places=False)
            return np.concatenate([(high @ x).ravel(), (x.conj().T @ x).ravel()])

        k = list(draw(LOOK))
        y = list(each(smooth, k))
        split = shells.spins * self.count * len(shells.columns)
        for degree in range(3, 11):
            new = draw(int(1.4 * len(terms(degree))) + LOOK - len(k) + 10)
            k += list(new)
            y += each(smooth, new)
            x, values = powers(np.array(k) / radius, degree)[0], np.array(y)
            self.fit = np.linalg.pinv(x[LOOK:], rcond=1e-13) @ values[LOOK:]
            off = np.abs(x[:LOOK] @ self.fit - values[:LOOK])
            self.miss = max(
                float(off[:, s].max() / np.abs(values[:, s]).max())
                for s in (slice(split), slice(split, None))
            )
            self.degree = degree
            if self.miss < PARTS:
                break

    def __call__(self, k):
        """[momentum, function, spin and orbital] for momenta k [momentum, 3] (Cartesian)."""
        n, columns = len(k), len(self.shells.columns)
        G = self.near @ self.shells.crystal.reciprocal
        q = (k[:, None] + G).reshape(-1, 3)
        x = self.shells.functions(np.tile(self.near, (n, 1)), q, places=False).reshape(n, len(G), columns)
        rest = powers(k / self.radius, self.degree)[0] @ self.fit
        split = self.shells.spins * self.count * columns
        a = rest[:, :split].reshape(n, self.shells.spins, self.count, columns) + self.low @ x[:, None]
        o, U = np.linalg.eigh(rest[:, split:].reshape(n, columns, columns) + x.conj().transpose(0, 2, 1) @ x)
        S = (U / np.sqrt(o)[:, None]) @ U[:, self.shells.mine].conj().transpose(0, 2, 1)
        return np.concatenate(list((a @ S[:, None]).transpose(1, 0, 2, 3)), axis=2)

    def slopes(self, k):
        """Their derivatives by the momentum, [direction, momentum, function, spin and orbital]."""
        ways = STEP * np.eye(3)
        return np.array([(self(k + w) - self(k - w)) / (2 * STEP) for w in ways])


def _root(O):
    """(O^(-1/2), eigenvalues, eigenvectors) of an overlap."""
    o, U = np.linalg.eigh(O)
    if o[0] < 1e-8 * o[-1]:
        raise ValueError(
            'The orbitals of the atoms depend on each other in this crystal: they cannot be made orthogonal.'
        )
    return (U / np.sqrt(o)) @ U.conj().T, o, U
