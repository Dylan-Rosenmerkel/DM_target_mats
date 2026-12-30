"""A slab whose two sides differ has a step in the potential from one side to the other. Repeated along z it would lose this step: the potential has to
come back to the same value after every cell, and a field across the empty space takes care of that, which the real slab does not have. A thin layer of
dipoles in the middle of the empty space takes the step up instead, and the potential is flat on both sides. J. Neugebauer and M. Scheffler, Phys. Rev.
B 46, 16067 (1992); L. Bengtsson, Phys. Rev. B 59, 12301 (1999)."""

import numpy as np

SOFT = 0.66  # bohr: the step is the integral of a Gaussian of this width, so that few plane waves describe it


class Layer:
    """at: where the layer is, as a fraction of the third side of the cell, which must stand upright on the other two.

    With M = sum of charge times height, for ions and electrons, the energy is 2 pi M^2 / volume. The potential and the forces are its derivatives, so all
    three belong together whatever the shape of the step, as long as no electrons sit there. The tails of the electrons always reach the layer a little,
    so where a symmetry swaps the two sides M is taken as zero and not computed: the rest of 1e-7 would break the symmetry that the program relies on."""

    def __init__(self, crystal, at):
        c = self.crystal = crystal
        if np.abs(c.cell[2, :2]).max() + np.abs(c.cell[:2, 2]).max() > 1e-6:
            raise ValueError('A dipole layer needs a cell whose third side stands upright on the other two.')
        if abs(sum(p.z for p in c.kinds) - c.electrons) > 1e-9:
            raise ValueError('A dipole layer needs a cell without a charge.')
        self.even = bool((c.rotations[:, 2, 2] == -1).any())
        height, at = c.cell[2, 2], at + c.moved[2]
        self.ions = np.array([p.z for p in c.kinds], float)
        # the height above the middle between two layers: a straight line that jumps back by the height of the cell at each layer
        self.heights = height * ((c.places[:, 2] - at) % 1 - 0.5)
        self.waves = np.flatnonzero((c.m[:, :2] == 0).all(axis=1) & (c.m[:, 2] != 0))
        n, G = c.m[self.waves, 2], c.G[self.waves, 2]
        self.line = 1j * height / (2 * np.pi * n) * np.exp(-2j * np.pi * n * at - (G * SOFT) ** 2 / 2)

    def moment(self, rho):
        """Of the whole cell, from the density of the electrons rho(G)."""
        if self.even:
            return 0.0
        return self.ions @ self.heights - self.crystal.volume * np.vdot(rho[self.waves], self.line).real

    def __call__(self, rho):
        """(energy, potential V(G) of an electron)."""
        field, V = 4 * np.pi * self.moment(rho) / self.crystal.volume, np.zeros(len(rho), complex)
        V[self.waves] = -field * self.line
        return field**2 * self.crystal.volume / (8 * np.pi), V

    def forces(self, rho):
        """On the ions [atom, direction]."""
        out = np.zeros((len(self.ions), 3))
        out[:, 2] = -4 * np.pi * self.moment(rho) / self.crystal.volume * self.ions
        return out
