"""What the symmetries of a crystal do to its states."""

import itertools

import numpy as np

from .projectors import halves, joined
from .pseudo import spin_turn


class Images:
    """A symmetry is a pair (number of a rotation of the crystal, 1 or -1). For -1 time runs backwards as well. States are arrays [spin and wave, state], with
    their plane waves m, a row of whole numbers for each."""

    def __init__(self, crystal):
        self.crystal = crystal

    def between(self, k, goal):
        """(turn, s, whole) of a symmetry that takes the momentum k (fractions) to goal = s k @ R + whole numbers."""
        for turn, s in itertools.product(range(len(self.crystal.rotations)), (1, -1)):
            home = goal - s * k @ self.crystal.rotations[turn]
            if np.abs(home - np.rint(home)).max() < 1e-6:
                return turn, s, np.rint(home).astype(int)
        raise ValueError(f'no symmetry leads from {k} to {goal}')

    def turned(self, m, x, turn, s):
        """(plane waves, states) after a symmetry of the crystal."""
        count = x.shape[1]
        x = halves(x, len(m)) * self._phase(m, turn)
        if s < 0:
            x = x.conj()
        return s * m @ self.crystal.rotations[turn], joined(self._spun(x, turn, s), count)

    def back(self, m, x, turn, s):
        """The reverse of turned() for states whose rows are still in the order of the first plane waves, m."""
        x = self._spun(halves(x, len(m)), turn, s, back=True)
        if s < 0:
            x = x.conj()
        return joined(x * self._phase(m, turn).conj(), x.shape[1] // (2 if self.crystal.spinor else 1))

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
