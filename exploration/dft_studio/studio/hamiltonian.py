"""Hamiltonians that people write themselves: from an empty lattice, or by changing the model of a finished run.

    h = Hamiltonian([[2.46, 0], [1.23, 2.13]], [('A', (1/3, 1/3)), ('B', (2/3, 2/3))], filled=1)
    h.pairs(lambda d, a, b: -2.7 if a != b else 0, reach=1.5)       # every pair closer than 1.5 A
    h.onsite(0.1, 'A')

A model is a list of orbitals in a cell and the energies between them, <a in the cell at 0 | H | b in the cell at R>. In momentum space
H(k) = sum_R exp(2 pi i k.R) H(R), with k in fractions of the reciprocal vectors.

Every way to add a term keeps the Hamiltonian Hermitian or says why it cannot. Lengths are in A, energies in eV. Needs numpy only: a copy of this
file goes into the folder of every run that uses it."""

import itertools
import math

import numpy as np

SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
LAYOUT = 3  # of the files that save() writes
EMPTY = 15.0  # A of empty space across a layer or a chain whose cell has fewer than three vectors
SMALL = 1e-10  # eV
TOUCH = 'The filled and the empty bands touch, so there is no number that belongs to the filled ones.'


class Hamiltonian:
    """cell: one, two or three vectors (A); orbitals: [(name, place in fractions of the cell)]; filled: how many bands are full, half of them if not
    given. spin=True makes two of every orbital, spin up and spin down along z, and `filled` counts both.

    Without spin, a band holds two electrons, one of each spin. double=False: only one, as in textbook models of electrons without spin.
    atoms: [(element, place)], for pictures; without them, every place that holds an orbital is drawn."""

    moved = 0.0  # eV: where the zero of energy lies now, on the scale the model started with

    def __init__(self, cell, orbitals, filled=None, spin=False, double=True, atoms=None):
        cell = [list(map(float, np.atleast_1d(v))) for v in cell]
        self.axes = tuple(range(len(cell)))  # the vectors along which the model repeats
        if not 1 <= len(cell) <= 3:
            raise ValueError('The cell needs one, two or three vectors.')
        full = np.zeros((3, 3))
        for i, v in enumerate(cell):
            full[i, : len(v)] = v
        for i in range(len(cell), 3):  # upright on the others
            others = full[:i]
            _, _, axes = np.linalg.svd(others)
            up = axes[-1] if i == 2 else axes[np.abs(axes[i:] @ [0, 1, 0]).argmax() + i]
            full[i] = EMPTY * up * (1 if up.sum() > 0 else -1)
        if abs(np.linalg.det(full)) < 1e-6:
            raise ValueError('The vectors of the cell lie in one plane or on one line.')
        self.cell = full
        names, at = [], []
        for name, place in orbitals:
            place = list(map(float, np.atleast_1d(place)))
            names += [f'{name} up', f'{name} down'] if spin else [str(name)]
            at += [place + [0.0] * (3 - len(place))] * (2 if spin else 1)
        if not names:
            raise ValueError('The model needs at least one orbital.')
        self.names, self.at = names, np.array(at)
        self.atoms = [(str(a), [*map(float, np.atleast_1d(x)), 0.0, 0.0][:3]) for a, x in atoms or ()]
        self.n = len(names)
        self.H = {(0, 0, 0): np.zeros((self.n, self.n), complex)}
        self.filled = self.n / 2 if filled is None else filled
        self.double = bool(double) and not spin
        self.pairs_of_spin = bool(spin)  # orbitals 2 i and 2 i + 1 are up and down of one orbital
        self.S = {(0, 0, 0): np.stack([np.kron(np.eye(self.n // 2), s) for s in SIGMA])} if spin else None
        # time reversal is this matrix after a complex conjugation; None: the conjugation alone
        self.turn = np.kron(np.eye(self.n // 2), 1j * SIGMA[1]) if spin else None
        self.rough = 1e-7  # eV: how far the model may be from a symmetry and still have it
        self.least = (
            0.0  # eV: a gap below this counts as none, because the model is not more exact; see closed()
        )
        self.r = None  # {R: [3, n, n]} (A) where the orbitals overlap; None: each sits at its place
        self.paired = False  # a superconductor: electrons and holes
        self.notes = []

    # ------------------------------------------------------------ looking
    def index(self, a):
        """The numbers of the orbitals that a number or a name stands for. Part of a name is enough: among 'Mo1 dz2', 'S2 pz', 'S3 pz', the names 'S' and
        'pz' both stand for the last two, and 'S2' for one."""
        if isinstance(a, (int, np.integer)):
            if not -self.n <= a < self.n:
                raise ValueError(f'There is no orbital number {a}; the model has {self.n}, counted from 0.')
            return (int(a) % self.n,)
        found = tuple(i for i, x in enumerate(self.names) if x == a or x.startswith(f'{a} '))
        if not found:  # 'Mo' or 'pz' or 'Mo d' among 'Mo1 dz2', 'S2 pz', ...
            words = str(a).split()
            found = tuple(i for i, x in enumerate(self.names) if words and all(w in _words(x) for w in words))
        if not found:
            raise ValueError(f'There is no orbital "{a}". The model has: {", ".join(self.names)}.')
        return found

    def matrix(self, k):
        """H(k) at momenta k [..., 3] in fractions of the reciprocal vectors."""
        k = np.asarray(k, float)
        R, h = np.array(list(self.H)), np.array(list(self.H.values()))
        return np.tensordot(np.exp(2j * np.pi * (k @ R.T)), h, 1)

    def bands(self, k):
        """Energies (eV), sorted, at the momenta k [n, 3]."""
        k = np.atleast_2d(np.asarray(k, float))
        return np.concatenate(
            [np.linalg.eigvalsh(self.matrix(k[i : i + 512])) for i in range(0, len(k), 512)]
        )

    def place(self, a, R=(0, 0, 0)):
        """Where an orbital sits (A)."""
        return (self.at[self.index(a)[0]] + np.array(R)) @ self.cell

    # ------------------------------------------------------------ adding
    def _add(self, t, rows, columns, R):
        """t (number or matrix) between the orbitals `rows` in the cell at 0 and `columns` in the cell at R, and the same backwards."""
        R = tuple(int(x) for x in R) + (0,) * (3 - len(R))
        if any(R[i] for i in range(3) if i not in self.axes):
            raise ValueError(f'The model does not repeat in the direction of {R}.')
        t = np.asarray(t, complex)
        if t.ndim == 0:
            if len(rows) != len(columns):
                raise ValueError('A number can only join orbitals of the same kind; give a matrix.')
            t = t * np.eye(len(rows))
        if t.shape != (len(rows), len(columns)):
            raise ValueError(
                f'The matrix has the shape {t.shape}; {(len(rows), len(columns))} is needed here.'
            )
        if not np.isfinite(t).all():
            raise ValueError('An energy is not a number.')
        back = tuple(-x for x in R)
        for key in (R, back):
            self.H.setdefault(key, np.zeros((self.n, self.n), complex))
        self.H[R][np.ix_(rows, columns)] += t
        self.H[back][np.ix_(columns, rows)] += t.conj().T

    def hop(self, t, a, b, R=(0, 0, 0)):
        """The energy t (eV) between orbital a and orbital b in the cell R away; the way back is added too. With spin, t may be a 2 x 2 matrix
        [[up up, up down], [down up, down down]]."""
        rows, columns = self.index(a), self.index(b)
        if rows == columns and not any(R):
            raise ValueError('A hop from an orbital to itself is an energy of its own: use onsite().')
        self._add(t, rows, columns, R)
        return self

    def onsite(self, energy, a=None):
        """The energy (eV) of orbital a, or of all; with spin it may be a Hermitian 2 x 2 matrix."""
        which = (
            [self.index(a)]
            if a is not None
            else [(i, i + 1) for i in range(0, self.n, 2)]
            if self.pairs_of_spin
            else [(i,) for i in range(self.n)]
        )
        e = np.asarray(energy, complex)
        if np.abs(e - e.conj().T).max() > SMALL:
            raise ValueError('The energy of an orbital must be real, and a matrix of energies Hermitian.')
        for rows in which:
            self._add(e / 2, rows, rows, (0, 0, 0))
        return self

    def neighbours(self, reach):
        """Every ordered pair of orbitals up to `reach` (A) apart: (a, b, R, d), d the vector from a to b. With spin, a and b stand for both spins."""
        step = 2 if self.pairs_of_spin else 1
        sites = np.arange(0, self.n, step)
        height = 1 / np.linalg.norm(np.linalg.inv(self.cell), axis=0)
        spread = np.ptp(self.at, axis=0)  # in cells: more than one if somebody wrote a place outside the cell
        reachable = [
            math.ceil(reach / height[i] + spread[i] + 1e-6) if i in self.axes else 0 for i in range(3)
        ]
        for R in itertools.product(*[range(-m, m + 1) for m in reachable]):
            d = (self.at[sites][None] + np.array(R) - self.at[sites][:, None]) @ self.cell
            for i, j in zip(*np.nonzero(np.linalg.norm(d, axis=2) <= reach + 1e-9)):
                if any(R) or i != j:
                    yield int(sites[i]), int(sites[j]), R, d[i, j]

    def pairs(self, energy, reach):
        """energy(d, a, b) for every pair of orbitals up to `reach` (A) apart: d is the vector from a to b, a and b are names. Returning 0 leaves a
        pair out. With spin the answer may be a 2 x 2 matrix."""
        label = [n.removesuffix(' up') if self.pairs_of_spin else n for n in self.names]
        width = 2 if self.pairs_of_spin else 1
        found = {}
        for a, b, R, d in self.neighbours(reach):
            t = np.asarray(energy(d, label[a], label[b]), complex)
            found[a, b, R] = t * np.eye(width) if t.ndim == 0 else t
        for (a, b, R), t in found.items():
            back = found[b, a, tuple(-x for x in R)]
            if t.shape != (width, width):
                raise ValueError(
                    f'The energy between {label[a]} and {label[b]} must be a number'
                    + (' or a 2 x 2 matrix.' if width == 2 else '.')
                )
            if np.abs(t - back.conj().T).max() > 1e-8:
                raise ValueError(
                    f'Not Hermitian: from {label[a]} to {label[b]} the energy is {_short(t)}, on the way back {_short(back)}. The one must be the complex '
                    'conjugate of the other.'
                )
            self._add(t / 2, range(a, a + width), range(b, b + width), R)
        if not found:
            raise ValueError(f'No two orbitals are closer than {reach} A.')
        return self

    def momentum(self, function, points=16):
        """Adds any Hermitian matrix function(k), with k = (kx, ky, kz) in 1/A and as many rows as the model has orbitals. It must repeat with the
        reciprocal lattice: write sin(kx a) / a where a formula for small momenta has kx."""
        back = 2 * np.pi * np.linalg.inv(self.cell).T

        def call(k):
            return np.asarray(function(k @ back), complex)

        trial = self.zone(4, random=True)
        for k in trial:
            m = call(k)
            if m.shape != (self.n, self.n):
                raise ValueError(
                    f'The matrix must have {self.n} rows and columns; it has the shape {m.shape}.'
                )
            if np.abs(m - m.conj().T).max() > 1e-8:
                raise ValueError('The matrix is not Hermitian.')
            for i in self.axes:
                if np.abs(call(k + np.eye(3)[i]) - m).max() > 1e-6 * max(1, np.abs(m).max()):
                    raise ValueError(
                        f'The matrix does not repeat with reciprocal vector {i + 1}. Every place in the crystal is alike, so it must. If the formula holds for '
                        'small momenta, write sin(k a) / a instead of k and 2 (1 - cos(k a)) / a^2 instead of k^2.'
                    )
        grid = [points if i in self.axes else 1 for i in range(3)]
        k = np.stack(np.meshgrid(*[np.arange(g) / g for g in grid], indexing='ij'), -1).reshape(-1, 3)
        values = np.array([call(q) for q in k])
        new = {}
        for R in itertools.product(*[range(-(g // 2), (g + 1) // 2) for g in grid]):
            h = np.tensordot(np.exp(-2j * np.pi * (k @ np.array(R))), values, 1) / len(k)
            if np.abs(h).max() > SMALL:
                new[R] = h
        R, h = (
            np.array(list(new) or [(0, 0, 0)]),
            np.array(list(new.values()) or [np.zeros((self.n, self.n))]),
        )
        for q in trial:
            wrong = np.abs(np.tensordot(np.exp(2j * np.pi * (R @ q)), h, 1) - call(q)).max()
            if wrong > 1e-3:
                raise ValueError(
                    f'The matrix changes too quickly for {points} momenta in each direction: {1e3 * wrong:.0f} meV off between them. Give more points, for example '
                    f'points={4 * points}.'
                )
        for R, h in new.items():
            self._add(h / 2, range(self.n), range(self.n), R)
        return self

    # ------------------------------------------------------------ fields and changes of the crystal
    def with_spin(self):
        """Two of every orbital, spin up and down, where the model had one for both."""
        if self.S is not None:
            return self
        two = np.eye(2)
        self.H = {R: np.kron(h, two) for R, h in self.H.items()}
        self.r = self.r and {R: np.stack([np.kron(c, two) for c in x]) for R, x in self.r.items()}
        self.S = {(0, 0, 0): np.stack([np.kron(np.eye(self.n), s) for s in SIGMA])}
        self.turn = np.kron(np.eye(self.n), 1j * SIGMA[1])
        self.names = [f'{x} {s}' for x in self.names for s in ('up', 'down')]
        self.at = np.repeat(self.at, 2, axis=0)
        self.n, self.filled, self.pairs_of_spin, self.double = 2 * self.n, 2 * self.filled, True, False
        return self

    def zeeman(self, field, a=None):
        """A field on the spins, (x, y, z) in eV: spins along it and against it end up 2 |field| apart. a: only on this orbital."""
        self.with_spin()
        field = np.asarray(field, float)
        if field.shape != (3,):
            raise ValueError('The field has three parts, along x, y and z.')
        for R, s in list(self.S.items()):
            h = np.tensordot(field, s, 1)
            if a is not None:
                mask = np.zeros(self.n)
                mask[list(self.index(a))] = 1
                h = h * np.add.outer(mask, mask) / 2
            self._add(h / 2, range(self.n), range(self.n), R)
        return self

    def potential(self, function):
        """function(place) in eV, with the place (A) of every orbital: an electric field across a layer, a step, a defect in a supercell."""
        for i, x in enumerate(self.at @ self.cell):
            v = float(function(x))
            if not math.isfinite(v):
                raise ValueError(f'The potential at {np.round(x, 3).tolist()} is not a number.')
            self._add(v / 2, (i,), (i,), (0, 0, 0))
        return self

    def strain(self, change, power=2.0):
        """Stretches the crystal by the matrix `change` (0.01: 1 %; one number: the same in every direction it repeats in). An energy between two
        orbitals falls as the distance to the power `power`; 2 is Harrison's rule for s and p orbitals."""
        if np.ndim(change) == 0:
            axes = np.linalg.qr(self.cell[list(self.axes)].T)[0]
            change = float(change) * axes @ axes.T
        change = np.asarray(change, float)
        if change.shape == (2, 2):
            change = np.pad(change, (0, 1))
        old, new = self.cell, self.cell @ (np.eye(3) + change)
        for R, h in self.H.items():
            d = self.at[None] + np.array(R) - self.at[:, None]
            before, after = (np.linalg.norm(d @ c, axis=2) for c in (old, new))
            apart = before > 1e-6
            h *= np.where(apart, np.where(apart, before, 1) / np.where(apart, after, 1), 1) ** power
        self.cell = new
        if self.r:
            self.r = {R: np.tensordot(np.eye(3) + change, x, ((0,), (0,))) for R, x in self.r.items()}
        return self

    def supercell(self, *times):
        """times: how many cells along each vector. Names get the number of their cell: 'A' -> 'A 1', 'A 2', ..."""
        times = np.array([*times, *(1,) * (3 - len(times))], int)
        if (times < 1).any() or any(times[i] > 1 for i in range(3) if i not in self.axes):
            raise ValueError(
                'Whole numbers from 1 up, and only along the vectors in which the model repeats.'
            )
        cells = np.array(list(np.ndindex(*times)))
        number, n = {tuple(c): i for i, c in enumerate(cells)}, self.n

        def grown(X, rows):
            out = {}
            for R, x in X.items():
                for i, c in enumerate(cells):
                    to = c + R
                    key, j = tuple(int(v) for v in to // times), number[tuple(to % times)]
                    y = out.setdefault(key, np.zeros((*rows, n * len(cells), n * len(cells)), complex))
                    y[..., i * n : (i + 1) * n, j * n : (j + 1) * n] += x
            return out

        self.H = grown(self.H, ())
        self.S = self.S and grown(self.S, (3,))
        self.r = None  # the places of the orbitals remain
        self.turn = None if self.turn is None else np.kron(np.eye(len(cells)), self.turn)
        self.at = np.concatenate([(self.at + c) / times for c in cells])
        self.atoms = [(a, ((np.array(x) + c) / times).tolist()) for c in cells for a, x in self.atoms]
        spin = ('up', 'down') if self.pairs_of_spin else ('',)
        base = [x.removesuffix(' up').removesuffix(' down') if self.pairs_of_spin else x for x in self.names]
        self.names = [
            f'{x} {i + 1} {spin[j % len(spin)]}'.strip()
            for i in range(len(cells))
            for j, x in enumerate(base)
        ]
        self.cell = self.cell * times[:, None]
        self.n, self.filled = n * len(cells), self.filled * len(cells)
        return self

    def cut(self, axis, cells):
        """A strip, a slab or a chain with ends: `cells` cells along vector number `axis` (0, 1 or 2), and nothing beyond."""
        if axis not in self.axes:
            raise ValueError(
                f'The model does not repeat along vector {axis}. It does along: {", ".join(map(str, self.axes))}.'
            )
        self.supercell(*[cells if i == axis else 1 for i in range(3)])
        for X in (self.H, self.S):
            for R in [R for R in X or () if R[axis]]:
                del X[R]
        self.axes = tuple(i for i in self.axes if i != axis)
        length = np.linalg.norm(self.cell[axis])
        self.at[:, axis] *= length / (length + EMPTY)
        self.atoms = [
            (a, [v * length / (length + EMPTY) if i == axis else v for i, v in enumerate(x)])
            for a, x in self.atoms
        ]
        self.cell[axis] *= (length + EMPTY) / length
        return self

    def flux(self, p, q):
        """A magnetic field across a layer: p / q of a flux quantum h / e through every cell, which makes the cell q times longer along the first vector.
        It turns the path of the electrons only; add zeeman() for the spins."""
        if len(self.axes) != 2:
            raise ValueError('A magnetic flux needs a model that repeats in two directions.')
        p, q = int(p), int(q)
        if q < 1:
            raise ValueError('p / q needs a whole number q from 1 up.')
        i, j = self.axes
        area = np.linalg.norm(np.cross(self.cell[i], self.cell[j]))
        self.supercell(*[q if a == i else 1 for a in range(3)])
        # Landau gauge, in units of the small cell: from (x, y) to (x', y') the phase 2 pi p/q (y' - y) (x + x') / 2; the next long cell is reached with
        # the magnetic translation exp(2 pi i p y), which makes all long cells alike
        x, y = self.at[:, i] * q, self.at[:, j]
        for X in (self.H, self.S):
            for R, h in (X or {}).items():
                x2, y2 = x + q * R[i], y + R[j]
                turn = (
                    p / q * np.subtract.outer(y, y2) * -1 * np.add.outer(x, x2) / 2 - p * R[i] * y2[None, :]
                )
                X[R] = h * np.exp(2j * np.pi * turn)
        return self.note(
            f'Magnetic flux: {p}/{q} h/e through every cell, {4.135667696e5 * p / q / area:.4g} T.'
        )

    def superconductor(self, pairing, level=0.0, reach=0.0):
        """Electrons and holes together (Bogoliubov-de Gennes). pairing: a number (eV), the same for every orbital, with opposite spins in a pair; or
        a function(d, a, b) for pairs of orbitals up to `reach` (A) apart, a number without spin and a 2 x 2 matrix with it. level: the Fermi level
        (eV), which becomes the zero of energy.

        The energies come in pairs E and -E, and the half below zero is filled. They are those of excitations: bands no longer count electrons."""
        if self.paired:
            raise ValueError('The model holds electrons and holes already.')
        if self.S is not None and self.turn is None:
            raise ValueError(
                'The orbitals of this run mix up and down in a way that does not show which ones form a pair. Repeat the run with a finer grid for the orbitals.'
            )
        n, D = self.n, {}
        if callable(pairing):
            width = 2 if self.pairs_of_spin else 1
            label = [x.removesuffix(' up') if self.pairs_of_spin else x for x in self.names]
            own = [(a, a, (0, 0, 0), np.zeros(3)) for a in range(0, n, width)]
            for a, b, R, d in itertools.chain(own, self.neighbours(reach) if reach > 0 else ()):
                t = np.asarray(pairing(d, label[a], label[b]), complex)
                if t.ndim == 0 and width == 2 and t != 0:
                    raise ValueError(
                        'With spin the pairing is a 2 x 2 matrix: [[up up, up down], [down up, down down]].'
                    )
                D.setdefault(R, np.zeros((n, n), complex))[a : a + width, b : b + width] = t
        else:
            self.with_spin()
            n = self.n
            D[0, 0, 0] = complex(pairing) * self.turn  # every state with its partner under time reversal
        for R, x in D.items():
            if np.abs(x + D[tuple(-v for v in R)].T).max() > 1e-8:
                raise ValueError(
                    'Two electrons cannot trade places without a change of sign, so the pairing from a to b must be minus the one from b to a (with spin: also '
                    'with the spins swapped).'
                )
        zero, new = np.zeros((n, n), complex), {}
        for R in {*self.H, *D}:
            h = self.H.get(R, zero) - (level * np.eye(n) if not any(R) else 0)
            new[R] = np.block([[h, D.get(R, zero)], [D.get(tuple(-v for v in R), zero).conj().T, -h.conj()]])
        self.H = new
        self.S = self.S and {
            R: np.stack([np.block([[c, 0 * c], [0 * c, -c.conj()]]) for c in s]) for R, s in self.S.items()
        }
        self.names = [f'{x} {w}' for w in ('electron', 'hole') for x in self.names]
        self.at, self.r = np.concatenate([self.at, self.at]), None
        self.n, self.filled, self.pairs_of_spin, self.paired, self.double = 2 * n, n, False, True, False
        self.turn, self.least = None, 0.0  # the pairing is exact, whatever the bands are
        self.moved += level
        return self

    def note(self, text):
        """A sentence for the page of the results."""
        self.notes.append(str(text))
        return self

    # ------------------------------------------------------------ asking
    def zone(self, points, random=False):
        """Momenta in fractions: `points` along every vector in which the model repeats, or that many random ones in all."""
        if random:
            k = np.random.default_rng(1).random((points, 3))
            k[:, [i for i in range(3) if i not in self.axes]] = 0
            return k
        grid = [np.arange(points) / points if i in self.axes else [0.0] for i in range(3)]
        return np.stack(np.meshgrid(*grid, indexing='ij'), -1).reshape(-1, 3)

    def usual(self):
        """How many momenta along every vector show the whole zone well enough. Fewer for a large model: its cell is large, and its zone small."""
        size = sum(self.n > n for n in (12, 40, 100))
        return [(1, 1, 1, 1), (401, 201, 101, 61), (40, 30, 18, 10), (14, 10, 8, 5)][len(self.axes)][size]

    def edges(self, points=None):
        """The highest filled and the lowest empty state: {'top', 'bottom': energies (eV), 'k_top', 'k_bottom', 'gap', 'direct': smallest distance at one
        momentum}. The best of a grid, then closer and closer around it."""
        n = self._whole()
        points = points or self.usual()
        k = self.zone(points)
        e = self.bands(k)
        near = np.array(
            [
                [x if i in self.axes else 0 for i, x in enumerate(v)]
                for v in itertools.product((-1, 0, 1), repeat=3)
            ]
        )
        near = np.unique(near, axis=0)

        def best(value):
            v = value(e)
            i = int(v.argmin())
            at, low, step = k[i], v[i], 1 / points
            for _ in range(0 if not len(self.axes) else 60 if self.n <= 40 else 30):
                v = value(self.bands(at + near * step))
                if v.max() - low < 1e-7:
                    break  # flat all around: closer would change nothing. A tip, as of a cone, goes on
                if v.min() < low - 1e-12:
                    at, low = at + near[v.argmin()] * step, v.min()
                else:
                    step /= 2
            return at % 1, float(low)

        k_top, top = best(lambda e: -e[:, n - 1])
        k_bottom, bottom = best(lambda e: e[:, n])
        return {
            'top': -top,
            'bottom': bottom,
            'gap': bottom + top,
            'direct': best(lambda e: e[:, n] - e[:, n - 1])[1],
            'k_top': k_top.tolist(),
            'k_bottom': k_bottom.tolist(),
        }

    def gap(self, points=None):
        """Between the filled and the empty bands (eV); negative where they overlap."""
        return self.edges(points)['gap']

    def closed(self):
        """A gap below this (eV) counts as none: what is left where bands touch, or the error of the calculation the model came from."""
        width = np.ptp(self.bands(self.zone(5)))
        return max(self.least, 2e-6 * float(width))

    def _whole(self):
        n = int(round(self.filled))
        if abs(n - self.filled) > 1e-6 or not 0 < n < self.n:
            raise ValueError(
                f'{self.filled:g} of {self.n} bands are filled, so there is no gap between filled and empty ones.'
            )
        return n

    def states(self, k):
        """The filled states [k, orbital, state] at the momenta k [n, 3]."""
        return np.linalg.eigh(self.matrix(k))[1][..., : self._whole()]

    def _turning(self, k):
        """(filled states [k, orbital, state], how fast they turn [k, vector of the model]) at the momenta k [n, 3]. The speed is that of the two states
        across the gap which turn fastest, |d H| / gap for these two alone: over a step shorter than 1 / speed they stay nearly the same."""
        n = self._whole()
        e, v = np.linalg.eigh(self.matrix(k))
        gap = e[:, n:, None] - e[:, None, :n]
        speed = np.zeros((len(k), len(self.axes)))
        R, h = np.array(list(self.H)), np.array(list(self.H.values()))
        phase = np.exp(2j * np.pi * (k @ R.T))
        for x, i in enumerate(self.axes):
            d = np.conj(np.swapaxes(v, -1, -2)) @ np.tensordot(2j * np.pi * R[:, i] * phase, h, 1) @ v
            own = np.real(np.diagonal(d, axis1=1, axis2=2))
            both = np.sqrt(4 * np.abs(d[:, n:, :n]) ** 2 + (own[:, n:, None] - own[:, None, :n]) ** 2)
            speed[:, x] = (both / np.maximum(gap, 1e-300)).max((1, 2))
        return v[..., :n], speed

    def centres(self, axis, k, step=0.7):
        """Where the filled electrons sit along vector `axis`, as fractions of it from 0 to 1, sorted: [line, state]. k [lines, 3]: the momentum of each
        line, its component along `axis` does not matter. Eigenvalues of the Wilson loop, with momenta where the states turn quickly: from one
        to the next they turn by at most `step`."""
        return self._centres(axis, k, step)[0]

    def _centres(self, axis, k, step):
        """The centres, and how fast the states of each line turn at most when the line moves along the other vectors [line, vector]."""
        k = np.atleast_2d(np.asarray(k, float)).copy()
        k[:, axis] = 0
        x = self.axes.index(axis)
        line, at = np.repeat(np.arange(len(k)), 12), np.tile(np.arange(12) / 12, len(k))
        new, u, speed = np.arange(len(line)), None, None
        while True:
            q = k[line[new]]
            q[:, axis] = at[new]
            found = [self._turning(part) for part in np.array_split(q, max(1, len(q) * self.n**2 // 500_000))]
            found = [np.concatenate(z) for z in zip(*found)]
            u, speed = found if u is None else (np.concatenate(z) for z in zip((u, speed), found))
            order = np.lexsort((at, line))
            line, at, u, speed = line[order], at[order], u[order], speed[order]
            first = np.searchsorted(line, np.arange(len(k)))
            after = np.arange(1, len(line) + 1)
            after[np.r_[first[1:], len(line)] - 1] = first
            long = (at[after] - at) % 1
            wide = np.nonzero(long * np.maximum(speed[:, x], speed[after, x]) > step)[0]
            if not len(wide):
                break
            if long[wide].min() < 1e-9 or len(line) > 4000 * len(k):
                raise ValueError(TOUCH)
            new = np.arange(len(line), len(line) + len(wide))
            line = np.r_[line, line[wide]]
            at = np.r_[at, (at[wide] + long[wide] / 2) % 1]
        # the orbitals sit at their places, not at the corner of the cell
        shift = np.exp(-2j * np.pi * long[:, None] * self.at[:, axis])
        left, _, right = np.linalg.svd(np.conj(np.swapaxes(u, -1, -2)) @ (shift[..., None] * u[after]))
        link, count = left @ right, np.diff(np.r_[first, len(line)])
        W = np.broadcast_to(np.eye(u.shape[-1], dtype=complex), (len(k), *link.shape[1:])).copy()
        for i in range(count.max()):
            on = i < count
            W[on] = W[on] @ link[first[on] + i]
        x = np.sort(-np.angle(np.linalg.eigvals(W)) / (2 * np.pi) % 1, axis=1)
        return x, np.maximum.reduceat(speed, first)

    def _flow(self, i, j, end, plane=0.0):
        """The centres along vector i while the momentum along vector j goes from 0 to `end`: (momenta, centres), close enough together to follow them."""
        across = [a for a in self.axes if a not in (i, j)]
        y, x, speed = np.zeros(0), None, None
        new = np.linspace(0, end, 9)
        while True:
            k = np.zeros((len(new), 3))
            k[:, j] = new
            k[:, across] = plane
            found = self._centres(i, k, 0.7)
            found = found[0], found[1][:, self.axes.index(j)]
            x, speed = found if x is None else (np.concatenate(z) for z in zip((x, speed), found))
            y = np.r_[y, new]
            order = np.argsort(y)
            x, y, speed = x[order], y[order], speed[order]
            long = np.diff(y)
            wide = long * np.maximum(speed[1:], speed[:-1]) > 0.7
            if not wide.any():
                return y, x
            if long[wide].min() < 1e-9 or len(y) > 4000:
                raise ValueError(TOUCH)
            new = (y[:-1] + long / 2)[wide]

    def chern(self):
        """The Chern number of the filled bands of a layer: how many channels run around its rim. For a layer in x and y, seen from +z: electrons run
        clockwise if it is positive. It counts how often the centres of the electrons go around the cell while the momentum crosses the zone."""
        if len(self.axes) != 2:
            raise ValueError('The Chern number belongs to a model that repeats in two directions.')
        i, j = self.axes
        _, x = self._flow(i, j, 1.0)
        moves = (np.diff(x.sum(1)) + 0.5) % 1 - 0.5
        normal = np.cross(self.cell[i], self.cell[j])
        return -int(round(moves.sum() * np.sign(normal[np.abs(normal).argmax()])))

    def centre(self):
        """Where the filled electrons of a chain sit, all together, along its cell from 0 to 1. Of a superconductor: 1/2 if it has a Majorana state at each
        end, else 0. Vanderbilt and King-Smith, Phys. Rev. B 48, 4442 (1993)."""
        if len(self.axes) != 1:
            raise ValueError('The centre of the electrons belongs to a chain.')
        i = self.axes[0]
        x = self.centres(i, [[0, 0, 0]], 0.02).sum() - (
            self.at[: self._whole(), i].sum() if self.paired else 0
        )
        return float(np.round(x, 6) % 1)

    def z2(self, plane=0.0):
        """1 for a topological insulator, 0 for an ordinary one: a layer with spin that is the same with time reversed. For a crystal: of the momenta whose
        component along the third vector is `plane`, 0 or 0.5; it is a strong topological insulator if the two differ. From the way the centres
        of the electrons move over half the zone: Soluyanov and Vanderbilt, Phys. Rev. B 83, 235401 (2011)."""
        if not self.reversal() or self.double:
            raise ValueError('This number belongs to models with spin that are the same with time reversed.')
        if len(self.axes) < 2:
            raise ValueError('This number belongs to layers and crystals.')
        _, x = self._flow(*self.axes[:2], 0.5, plane)
        # follow the middle of the widest free stretch and count the centres it jumps over
        free = np.diff(np.c_[x, x[:, :1] + 1], axis=1)
        w = free.argmax(1)
        lines = np.arange(len(x))
        z = (x[lines, w] + free[lines, w] / 2) % 1
        jumps = 0
        for a, b, c in zip(z[:-1], z[1:], x[1:]):
            lo, hi = min(a, b), max(a, b)
            jumps += int(((c > lo) & (c < hi)).sum())
        return jumps % 2

    def reversal(self):
        """Whether the model is the same with time running backwards. None where that is not known: a superconductor."""
        if self.turn is not None:
            u = self.turn
            return all(np.abs(u @ h.conj() @ u.conj().T - h).max() < self.rough for h in self.H.values())
        if self.S is not None or self.paired:
            return None
        return all(np.abs(h.imag).max() < self.rough for h in self.H.values())

    def density(self, points=None, warmth=0.01):
        """(rho [n, n], level): the density matrix within a cell, <a^dagger_i a_j>, and the Fermi level, with the bands filled up to `filled`. Its diagonal is how
        many states of each orbital are filled. For models whose energies depend on it: repeat until it stays the same. warmth: of the
        occupation (eV)."""
        k = self.zone(points or max(4, self.usual() // 2))
        rho, all_e, vectors = np.zeros((self.n, self.n), complex), [], []
        for part in np.array_split(k, max(1, len(k) * self.n**2 // 2_000_000)):
            e, v = np.linalg.eigh(self.matrix(part))
            all_e.append(e)
            vectors.append(v)
        e = np.concatenate(all_e)
        lo, hi = e.min() - 1, e.max() + 1
        for _ in range(60):
            level = (lo + hi) / 2
            lo, hi = (level, hi) if _fill(e - level, warmth).sum() < self.filled * len(k) else (lo, level)
        for e, v in zip(all_e, vectors):
            f = _fill(e - level, warmth)
            rho += np.einsum('kin,kn,kjn->ij', v.conj(), f, v)
        return rho / len(k), level

    # ------------------------------------------------------------ files
    def save(self, path, short=False):
        """short: energies to 1 ueV, a tenth of the size, but slower to write."""
        R = sorted({*self.H, *(self.S or {}), *(self.r or {})})
        zero = np.zeros((self.n, self.n), complex)
        more = {}
        if self.turn is not None:
            more['turn'] = self.turn
        if self.S is not None:
            more['S'] = np.array([self.S.get(x, np.zeros((3, self.n, self.n), complex)) for x in R])
        if self.r is not None:
            more['r'] = np.array([self.r.get(x, np.zeros((3, self.n, self.n), complex)) for x in R])
        H = np.array([self.H.get(x, zero) for x in R])
        if short:
            H, more = _rounded(H), {k: _rounded(x) for k, x in more.items()}
            self.rough = max(self.rough, 1e-5)
        (np.savez_compressed if short else np.savez)(
            path,
            layout=LAYOUT,
            cell=self.cell,
            at=self.at,
            names=np.array(self.names),
            R=np.array(R, int),
            H=H,
            atoms=np.array([a for a, _ in self.atoms], dtype='U40'),
            places=np.array([x for _, x in self.atoms], float).reshape(-1, 3),
            axes=np.array(self.axes, int),
            about=np.array(
                [
                    self.filled,
                    self.double,
                    self.pairs_of_spin,
                    self.paired,
                    self.rough,
                    self.least,
                    self.moved,
                ],
                float,
            ),
            notes=np.array(self.notes, dtype='U400'),
            **more,
        )

    @classmethod
    def load(cls, path):
        with np.load(path) as f:
            if 'layout' not in f or int(f['layout']) != LAYOUT:
                raise ValueError(
                    'This model was saved by another version of Studio. Run the calculation again.'
                )
            h = cls.__new__(cls)
            h.cell, h.at, h.names, h.notes = (
                f['cell'],
                f['at'],
                [str(x) for x in f['names']],
                [str(x) for x in f['notes']],
            )
            R = [tuple(int(v) for v in x) for x in f['R']]
            h.n = len(h.names)
            h.atoms = [(str(a), x.tolist()) for a, x in zip(f['atoms'], f['places'])]
            h.H, h.S, h.r = (dict(zip(R, f[x].astype(complex))) if x in f else None for x in ('H', 'S', 'r'))
            h.axes = tuple(int(i) for i in f['axes'])
            h.filled = float(f['about'][0])
            h.double, h.pairs_of_spin, h.paired = (bool(x) for x in f['about'][1:4])
            h.rough, h.least = float(f['about'][4]), float(f['about'][5])
            h.moved = float(f['about'][6]) if len(f['about']) > 6 else 0.0
            h.turn = f.get('turn')
        return h


def _rounded(x):
    return (np.rint(x.real * 1e6) / 1e6 + 1j * np.rint(x.imag * 1e6) / 1e6).astype(np.complex64)


def _words(name):
    """'Mo1 dz2 up' -> Mo1, Mo, dz2, d, up."""
    w = name.split()
    return {*w, w[0].rstrip('0123456789'), *(x[0] for x in w[1:] if x[0] in 'spdf')}


def _fill(e, warmth):
    return 1 / (1 + np.exp(np.clip(e / warmth, -60, 60)))


def _short(t):
    return f'{complex(t.ravel()[0]):.4g}' if t.size == 1 else str(np.round(t, 4).tolist())
