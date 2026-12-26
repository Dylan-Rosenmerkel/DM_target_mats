"""The stress of a ground state, Hartree per bohr^3: how the total energy changes when the cell is strained, divided by the volume. Positive: the cell
wants to shrink. The atoms keep their places in fractions of the cell.

The states are stationary, so their coefficients can be held (Hellmann and Feynman; Nielsen and Martin, Phys. Rev. B 32, 3780 (1985)): only the
lengths of the plane waves and the volume change. The kinetic energy is differentiated by hand. All that depends on the density goes through the same
program as the energy itself, in a cell that is a little larger and one that is a little smaller. What holds for the energy of a functional therefore
holds for its stress, whichever functional it is."""

import copy

import numpy as np

from .projectors import Projectors, halves
from .scf import Energy, Momentum
from .team import ALONE
from .transform import turned

VOIGT = (
    (0, 0),
    (1, 1),
    (2, 2),
    (1, 2),
    (0, 2),
    (0, 1),
)  # the usual order of the components: xx yy zz yz xz xy
STEP = 3e-4  # strain of the two cells between which the energies are compared
SHELL = 0.15  # width of the shell beyond the cutoff that missing() looks at, as a part of the cutoff


def strained(crystal, strain, ions=True):
    """The crystal in a strained cell, with the same plane waves (the same integers m). ions: with their energy."""
    c = copy.copy(crystal)
    c.cell = crystal.cell @ (np.eye(3) + strain)
    c.volume = abs(np.linalg.det(c.cell))
    c.reciprocal = 2 * np.pi * np.linalg.inv(c.cell).T
    c.G = c.m @ c.reciprocal
    c.g2 = (c.G**2).sum(axis=1)
    c.lengths, c.shell = np.sqrt(c.g2), np.arange(len(c.g2))
    c.ewald = c._ewald() if ions else None
    if c.shells:
        c.shells = copy.copy(c.shells)
        c.shells.crystal = c
    return c


def allowed(crystal):
    """The strains that keep every symmetry of the crystal, orthonormal, [strain, 3, 3]: one for a cubic crystal, six without symmetry. The stress is
    a sum of them."""
    change = np.linalg.inv(crystal.cell)
    turns = [change @ R.T @ crystal.cell for R in crystal.rotations]
    found = []
    for a in range(3):
        for b in range(a, 3):
            e = np.zeros((3, 3))
            e[a, b] = e[b, a] = 1
            found.append(sum(R @ e @ R.T for R in turns).ravel() / len(turns))
    _, size, rows = np.linalg.svd(found)
    return rows[: (size > 1e-8).sum()].reshape(-1, 3, 3)


def stress(crystal, result, more=(), each=ALONE):
    """[3, 3] for a fixed set of plane waves. result: of scf.ground_state. more: functions of the crystal with energies that
    come on top, such as that of D3 or of the exact exchange."""
    c, energy, ways = crystal, result['energy_of'], allowed(crystal)
    cells = [(strained(c, STEP * e), strained(c, -STEP * e)) for e in ways]
    density = np.array([x for x in (result['density'], result['kinetic']) if x is not None])

    def of_density(s):
        parts, _, _ = Energy(s, energy.functional, each)(density * (c.volume / s.volume))
        return sum(parts.values()) + s.ewald + sum(f(s) for f in more)

    out = np.array([(of_density(a) - of_density(b)) / (2 * STEP) for a, b in cells])
    weights = result['weights'][:, None] * result['occupations']
    points, states = result['points'], result['states']
    out += sum(points.every(_of_states, states, weights, ways=ways, W=result['W'], U=result['U']))
    return np.tensordot(out, ways, 1) / c.volume


def _of_states(point, states, weights, ways, W, U):
    """The derivative of the energy of the states of one momentum by each of the strains, [strain]."""
    use = weights > 1e-12
    states = states[:, use] * np.sqrt(weights[use])
    out = np.tensordot(ways, _moving(point, states, W), 2)
    for i, e in enumerate(ways):
        up, down = (_bound(strained(point.crystal, s * e, False), point, states, U) for s in (STEP, -STEP))
        out[i] += (up - down) / (2 * STEP)
    return out


def _bound(c, point, states, U):
    """The energy of the states in the projectors of the crystal c, with those of the shells that have a Hubbard U."""
    orbitals = c.shells.projectors(point.m, (point.m + point.k) @ c.reciprocal) if c.shells else None
    of_atoms = Projectors(c, point.m, point.k, orbitals=orbitals, kept=(), team=point.team)
    if c.shells:
        of_atoms.set(U)
    return of_atoms.energy(states)


def _moving(point, states, W):
    """What the kinetic energy adds to the derivative by the strain, [3, 3]. W: the potential on its density, if the functional has one."""
    c, x = point.crystal, halves(states, len(point.m))
    q = (point.m + point.k) @ c.reciprocal
    out = -(q.T * (np.abs(x) ** 2).sum(axis=1)) @ q
    if W is not None:
        grid = turned(c.real(W, point.size))
        slopes = [x * q[:, a, None] for a in range(3)]
        out -= [
            [np.vdot(s, y).real for s in slopes] for y in (point._on_grid(s, grid, False) for s in slopes)
        ]
    return out


def missing(crystal, result):
    """What the stress lacks because it counts a fixed set of plane waves, [3, 3]. A larger cell has more of them below the same cutoff, and each one
    lowers the energy. How much, follows in second order from the waves just beyond the cutoff."""
    weights, ways = result['weights'][:, None] * result['occupations'], allowed(crystal)
    lists = result['states'], weights, result['bands']
    out = sum(result['points'].every(_beyond, *lists, V=result['V'], W=result['W'], U=result['U']))
    return np.tensordot(np.tensordot(ways, out, 2), ways, 1) / crystal.volume


def _beyond(point, states, weights, energies, V, W, U):
    """The same from the states of one momentum, not symmetrised and not divided by the volume."""
    c = point.crystal
    use, top = weights > 1e-12, c.cutoff * (1 + SHELL)
    q2 = (((c.m + point.k) @ c.reciprocal) ** 2).sum(axis=1)
    wide = Momentum(c, point.k, c.m[q2 <= 2 * top])
    old = 2 * wide.kinetic <= 2 * c.cutoff  # both lists have the same order
    x = np.zeros((wide.dimension, use.sum()), wide.kind)
    x[np.tile(old, wide.parts)] = states[:, use]
    wide.set(V, W, shells=U)
    y = np.abs(wide.double(x)) ** 2 / (wide.diagonal[:, None] - energies[use]) @ weights[use]
    y = y.reshape(wide.parts, -1).sum(axis=0)[~old]
    beyond = (wide.kinetic[~old] - c.cutoff) / (top - c.cutoff)
    # the value at the cutoff itself, from the straight line through the shell
    y *= (4 - 6 * beyond) / (top - c.cutoff)
    q = ((wide.m + wide.k) @ c.reciprocal)[~old]
    return -(q.T * y) @ q
