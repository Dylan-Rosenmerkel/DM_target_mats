"""The projectors of the atoms at one momentum, and what the nonlocal part of the pseudopotentials does to a state.

Every atom has some 8 to 18 of them, each with as many numbers as a state. For all momenta of a large cell together they would need far more memory than
the states: 50 GB for 128 atoms of silicon. They follow from a few functions per element and one phase per atom, though, in less time than one product
with all states takes. So they are kept only as long as there is room (see scf.ROOM), and otherwise made for some atoms at a time whenever they are
needed. Those in single precision stay longest, because most products are made with them."""

import math
import weakref

import numpy as np
import scipy.linalg

from .pseudo import harmonics
from .team import ALONE, SMALL
from .transform import ROOT

BLOCK = 1e7  # numbers in the projectors that are made at a time
BOTH = (
    True,
    False,
)  # which arrays stay in memory: those in single precision, which most products need, and those in double precision


def halves(x, n):
    """Spinors [spin and wave, state] as twice as many functions of n waves, [wave, state and spin]. States without spin stay what they are."""
    return x if len(x) == n else x.reshape(n, -1, order='F')


def joined(y, states):
    """The way back from halves()."""
    return y if y.shape[1] == states else y.reshape(-1, states, order='F')


def onto(B, x):
    """<B|x>: the share of every projector, [projector, state] or [spin and projector, state]."""
    return joined(B.conj().T @ halves(x, len(B)), x.shape[1])


def out_of(B, a):
    """sum B a: the way back from onto()."""
    return joined(B @ halves(a, B.shape[1]), a.shape[1])


def assembled(blocks, spinor):
    """The strengths of all projectors from those of each atom and angular momentum. For spinors every block is [spin and projector, spin and
    projector], and so is the whole."""
    if not blocks:
        return np.zeros((0, 0))
    if not spinor:
        return scipy.linalg.block_diag(*blocks)
    quarters = [[[b.reshape(2, len(b) // 2, 2, -1)[i, :, j] for b in blocks] for j in (0, 1)] for i in (0, 1)]
    return np.block([[scipy.linalg.block_diag(*q) for q in row] for row in quarters])


class Piece:
    """Some of the projectors, which no strength connects with the others. make(single): the array [wave, projector], in single precision or not.
    kept: for which of the two it stays in memory."""

    def __init__(self, make, strengths=None, kept=BOTH):
        self.make, self.kept, self.held = make, kept, {}
        if strengths is not None:
            self.set(strengths)

    def set(self, strengths):
        self.D = strengths
        self.thin_D = strengths.astype(np.complex64 if np.iscomplexobj(strengths) else np.float32)

    def vectors(self, single):
        if single in self.held:
            return self.held[single]
        B = self.make(single)
        if single in self.kept:
            self.held[single] = B
        return B


class Projectors:
    """At the momentum k with the plane waves m, for states as Momentum has them.

    twins: the Twins of a momentum whose states are given by the shares of cosines and sines. orbitals: further projectors [plane wave, projector],
    those with a Hubbard U. kept: see Piece. A crystal with a real Hamiltonian has two real projectors for each complex
    one: in every piece all the real parts come first and then the imaginary parts."""

    def __init__(self, crystal, m, k, twins=None, orbitals=None, kept=BOTH, team=None):
        c = self.crystal = crystal
        self.m, self.k, self.twins, self.team = m, np.asarray(k, float), twins, team or ALONE
        self.parts = 2 if c.spinor else 1
        q = (m + self.k) @ c.reciprocal
        size, front = np.linalg.norm(q, axis=1), 4 * np.pi / math.sqrt(c.volume)
        self.shapes = {}  # for each element and angular momentum: ((-i)^l, the real functions [wave, projector] of an atom at the origin)
        for p in c.species:
            self.shapes[p] = []
            for l in sorted(set(p.l)):
                radial = [front * p.projector(i, size) for i, x in enumerate(p.l) if x == l]
                f = np.array([r * y for y in harmonics(l, q) for r in radial]).T
                self.shapes[p].append(((-1j) ** l, {False: f, True: f.astype(np.float32)}))
        self.low = m.min(axis=0)
        self.counts = [sum(f[False].shape[1] for _, f in self.shapes[p]) for p in c.kinds]
        groups, room = [[]], math.inf if len(kept) == 2 else BLOCK / len(m)
        for atom, n in enumerate(self.counts):
            if groups[-1] and n + sum(self.counts[a] for a in groups[-1]) > room:
                groups.append([])
            groups[-1].append(atom)
        # With an ordinary reference back to this object the two would hold on to each other. Their memory, the largest part of a small crystal's, would
        # then stay until Python looks for such knots, which it seldom does
        whole = weakref.ref(self)
        self.of_atoms = [
            (
                atoms,
                Piece(lambda single, atoms=atoms: whole()._made(atoms, single), self._strengths(atoms), kept),
            )
            for atoms in groups
            if any(self.counts[a] for a in atoms)
        ]
        self.pieces = [piece for _, piece in self.of_atoms]
        self.of_shells, self.orbitals = None, orbitals
        if orbitals is not None:
            real = self._real(orbitals)
            thin = np.complex64 if np.iscomplexobj(real) else np.float32
            self.of_shells = Piece(lambda single: np.asfortranarray(real, thin if single else None))
            self.pieces.append(self.of_shells)
        self.steady = None

    def _strengths(self, atoms):
        kinds = [self.crystal.kinds[a] for a in atoms]
        D = assembled(
            [p.strengths(l, self.crystal.spinor) for p in kinds for l in sorted(set(p.l))],
            self.crystal.spinor,
        )
        return scipy.linalg.block_diag(D, D) if self.crystal.real_matrix else D

    def set(self, strengths):
        """The potentials of the shells with a Hubbard U, a matrix for each."""
        D = assembled(strengths, self.crystal.spinor)
        self.of_shells.set(scipy.linalg.block_diag(D, D) if self.crystal.real_matrix else D)

    def _real(self, B):
        """Functions of plane waves as this momentum has them."""
        if self.crystal.real_matrix:
            return np.hstack([B.real, B.imag])
        return self.twins.shares(B).real if self.twins else B

    def _made(self, atoms, single, rows=None):
        """The projectors of some atoms, [wave, projector]. rows: numbers of the waves, if not all are wanted."""
        c, m = self.crystal, self.m if rows is None else self.m[rows]
        kind = np.dtype(np.float32 if single else float)
        n = sum(self.counts[a] for a in atoms)
        both = c.real_matrix  # a column for the real part and one for the imaginary part
        real = both or self.twins is not None
        out = np.empty(
            (len(m), 2 * n if both else n), kind if real else np.result_type(kind, np.complex64), order='F'
        )
        at = m - self.low
        steps = [np.arange(top + 1) + low + k for top, low, k in zip(at.max(axis=0), self.low, self.k)]
        if self.twins:  # the projectors at a wave and at its twin are conjugate to each other
            cosine, sine = np.zeros(len(self.m)), np.zeros(len(self.m))
            cosine[self.twins.a], cosine[self.twins.alone], sine[self.twins.b] = 1 / ROOT, 1, -1 / ROOT
            cosine, sine = (cosine, sine) if rows is None else (cosine[rows], sine[rows])

        def fill(some):
            some, column = slice(*some), 0
            for a in atoms:
                phase = 1.0
                for i, x in enumerate(c.places[a]):
                    phase = phase * np.exp(-2j * np.pi * x * steps[i])[at[some, i]]
                for factor, shapes in self.shapes[c.kinds[a]]:
                    y = factor * phase
                    f = shapes[single][some] if rows is None else shapes[single][rows[some]]
                    to = out[some, column : column + f.shape[1]]
                    if self.twins:
                        to[:] = (cosine[some] * y.real + sine[some] * y.imag).astype(kind)[:, None] * f
                    elif both:
                        to[:] = y.real.astype(kind)[:, None] * f
                        out[some, n + column : n + column + f.shape[1]] = y.imag.astype(kind)[:, None] * f
                    else:
                        to.real, to.imag = (part.astype(kind)[:, None] * f for part in (y.real, y.imag))
                    column += f.shape[1]

        parts = self.team.ranges(len(m)) if out.size > SMALL else [(0, len(m))]
        list(self.team(fill, parts))
        return out

    def _diagonal(self, B, D):
        """The diagonal of B D B^+ for each direction of the spin."""
        n = B.shape[1]
        ways = [slice(i * n, (i + 1) * n) for i in range(self.parts)]
        return np.array([np.einsum('ij,ij->i', B @ D[s, s], B.conj()).real for s in ways])

    def diagonal(self):
        """What all of it adds to the diagonal of the Hamiltonian, [spin and wave]. The place of an atom has no influence, since its phase cancels.
        For cosines and sines this is the mean of both."""
        if self.steady is None:
            spinor, self.steady = self.crystal.spinor, np.zeros((self.parts, len(self.m)))
            for p in self.crystal.species:
                atoms = sum(q is p for q in self.crystal.kinds)
                for l, (_, f) in zip(sorted(set(p.l)), self.shapes[p]):
                    D = assembled([p.strengths(l, spinor)], spinor)
                    self.steady += atoms * self._diagonal(f[False], D)
        out = self.steady
        if self.of_shells:
            out = out + self._diagonal(self.of_shells.vectors(False), self.of_shells.D)
        return out.ravel()

    def shares(self, B, x):
        """As onto(), by the whole team."""
        return joined(self.team.overlap(B, halves(x, len(B))), x.shape[1])

    def __call__(self, x):
        """sum B D <B|x> for states x, in their precision."""
        single, out = x.dtype.char in 'fF', 0
        for piece in self.pieces:
            B = piece.vectors(single)
            a = (piece.thin_D if single else piece.D) @ self.shares(B, x)
            out = out + joined(self.team.times(B, halves(a, B.shape[1])), x.shape[1])
        return out

    def energy(self, x):
        """The sum of <x| B D B^+ |x> over the states."""
        shares = [(piece.D, self.shares(piece.vectors(False), x)) for piece in self.pieces]
        return sum(np.vdot(a, D @ a).real for D, a in shares)

    def matrix(self, some):
        """The same as a matrix between some of the waves [spin and wave, spin and wave]; some: their numbers."""
        n = self.parts * len(some)
        out = np.zeros((n, n), float if self.crystal.real_matrix or self.twins else complex)
        for atoms, piece in [*self.of_atoms, (None, self.of_shells)]:
            if piece is None:
                continue
            B = piece.vectors(False)[some] if False in piece.kept else self._made(atoms, False, some)
            B = np.kron(np.eye(self.parts), B)
            out += B @ piece.D @ B.conj().T
        return out
