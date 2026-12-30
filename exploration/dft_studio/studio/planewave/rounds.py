"""What to go on with after a round of exact exchange.

A round finds the states in a fixed exchange V[Q] that belongs to a density matrix Q, and ends with states whose density matrix is P. The next round could
take V[P]. For most crystals that settles in three rounds, but where a change of Q moves the states nearly as far as itself it takes a hundred.

V is linear in the density matrix, so the exchange of a mixture of earlier rounds is known without more work:

    V[sum c_i P_i] = sum c_i V[P_i]

The mixture is the one for which the steps R_i = P_i - Q_i of the last rounds, mixed in the same way, come closest to zero (Anderson, J. ACM 12, 547 (1965);
Pulay, Chem. Phys. Lett. 73, 393 (1980)): sum c_i = 1 and |sum c_i R_i|^2 + sum c_i^2 e_i as small as possible. e_i is the error of R_i, because no round is solved
to the end. Without it the mixture follows the noise once the steps are small."""

import numpy as np

KEEP = 4  # steps that are mixed
ERROR = 5.0  # |error of R|^2 for each Hartree that the energy at the end of a round may be off. Measured for germanium and for silicon on germanium


def _single(x):
    return x.astype(np.complex64 if np.iscomplexobj(x) else np.float32)


def _double(x):
    return x.astype(complex if np.iscomplexobj(x) else float)


def difference(a, b):
    """|a a^+ - b b^+|^2 for two sets of states. As tr(P_a P_a) + tr(P_b P_b) - 2 tr(P_a P_b) it would be lost in the rounding."""
    small = np.linalg.qr(np.hstack([a, b]), mode='r')
    a, b = small[:, : a.shape[1]], small[:, a.shape[1] :]
    return float((np.abs(a @ a.conj().T - b @ b.conj().T) ** 2).sum())


class Rounds:
    """keep: how many steps are mixed; 1 for V[P] alone."""

    def __init__(self, keep=KEEP):
        self.keep = keep
        # of every round, in single precision: the states at each momentum, times the root of their electrons, and the vectors F with V[P] = - F F^+
        self.states, self.vectors = [], []
        self.inputs, self.errors = [], []  # Q_i as numbers for the P, and e_i
        self.apart = np.zeros((0, 0))  # |P_i - P_j|^2
        self.energies = np.zeros((0, 0))  # tr(P_i V[P_j])

    def add(self, states, electrons, weights, vectors):
        """The end of a round. For every momentum: the states, the electrons in each of them, the weight of the momentum, and the vectors of their exchange."""
        # so that |P_i - P_j|^2 has the weight of the momentum once
        root = [w**0.25 for w in weights]
        mine = [_single(x * np.sqrt(f) * r) for x, f, r in zip(states, electrons, root)]
        self.states.append(mine)
        self.vectors.append([_single(F) for F in vectors])
        self.roots, n = root, len(self.states)
        for name in ('apart', 'energies'):
            table = np.zeros((n, n))
            table[:-1, :-1] = getattr(self, name)
            setattr(self, name, table)
        for i, x in enumerate(self.states[:-1]):
            if x is not None:
                self.apart[-1, i] = self.apart[i, -1] = sum(difference(a, b) for a, b in zip(mine, x))
        for i, F in enumerate(self.vectors):
            if F is not None:
                both = (self._felt(F, mine) + self._felt(self.vectors[-1], self.states[i])) / 2
                self.energies[-1, i] = self.energies[i, -1] = both

    def _felt(self, vectors, states):
        """tr(P V) for V = - F F^+."""
        return -sum(
            r**2 * float((np.abs(_double(F).conj().T @ x) ** 2).sum())
            for F, x, r in zip(vectors, states, self.roots)
        )

    def step(self):
        """|P - Q|^2 of the last round."""
        R = np.eye(len(self.states))[-1]
        R[: len(self.inputs)] -= self.inputs[-1]
        return self._products(R)

    def _products(self, R):
        """tr(A B) for sums A = sum_i R_i P_i, B whose numbers R add up to zero."""
        return -R @ self.apart @ R.T / 2

    def mixture(self):
        """The numbers c for the density matrices P of all rounds."""
        n = len(self.states)
        c = np.eye(n)[-1]
        steps = range(max(0, len(self.inputs) - self.keep), len(self.inputs))
        if len(steps) > 1:
            R = np.zeros((len(steps), n))
            for row, i in zip(R, steps):
                row[i + 1] = 1
                row[: i + 1] -= self.inputs[i]
            B = self._products(R) + np.diag([self.errors[i] for i in steps])
            size = np.sqrt(B.diagonal())
            a = np.linalg.solve(B / np.outer(size, size), 1 / size) / size
            c = np.zeros(n)
            c[[i + 1 for i in steps]] = a / a.sum()
        return c

    @staticmethod
    def _on(F, x):
        F = _double(F)
        return F @ (F.conj().T @ x)

    def go_on(self, states, vectors, shaped, goal):
        """(the vectors of the next fixed exchange for each momentum, the constant energy that belongs to it). states, vectors: those of the last round.
        For these states the new exchange is exact. shaped: makes vectors from the states and what the exchange does to them. goal: how exactly (Hartree) the next
        round will be solved."""
        c = self.mixture()
        used = np.flatnonzero(c)
        new = vectors
        if len(used) > 1:
            try:
                new = [
                    shaped(x, sum(-c[i] * self._on(self.vectors[i][k], x) for i in used))[0]
                    for k, x in enumerate(states)
                ]
            except np.linalg.LinAlgError:  # the mixture would push some states up
                c = np.eye(len(c))[-1]
        self.inputs.append(c)
        self.errors.append(ERROR * goal)
        # what no later step can need
        for i in range(len(self.states) - self.keep + 1):
            self.vectors[i] = None
        for i in range(len(self.states) - 2 * self.keep + 1):
            self.states[i] = None
        return new, float(c @ self.energies @ c) / 2
