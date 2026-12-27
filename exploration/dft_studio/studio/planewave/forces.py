"""Forces on the atoms at the end of a self-consistent cycle, Hartree per bohr. By Hellmann and Feynman only the parts of the energy that contain the
positions count: the local potential, the projectors, the charge of the inner electrons and the ions among themselves."""

import numpy as np
from scipy.special import erfc

from .projectors import assembled
from .team import ALONE


def forces(crystal, result, each=ALONE):
    """[atom, direction]. result: of scf.ground_state. each: the Team that shares the work."""
    c = crystal
    weights = result['weights'][:, None] * result['occupations']
    out = _ions(c) + result['pull'] + _local(c, result, each)
    if result['energy_of'].layer:
        out += result['energy_of'].layer.forces(result['density'])
    out += sum(result['points'].every(_projectors, result['states'], weights))
    if c.shells:
        out -= sum(result['points'].every(_shells, result['states'], weights, V=result['V'], U=result['U']))
    if len(c.rotations) > 1:
        out = _symmetrise(c, out)
    return out - out.mean(axis=0)


def _local(c, result, each):
    """Those of the parts of an atom that move with it as a whole: dE/dx = sum f*(G) shape(G) (-iG) exp(-iGx)."""
    rho, parts_of = result['density'], result['energy_of']
    # the inner electrons and those of a free atom are the same for both directions of the spin, so of the potentials of a magnet they meet the mean
    V, V_used, W = (
        None if x is None else np.atleast_2d(x).mean(axis=0) for x in map(result.get, ('V', 'V_used', 'W'))
    )
    potential_xc = V - parts_of.electrostatic(rho)
    # the density is not perfectly self-consistent: the free atoms carry the change of the potential with them
    late = V - V_used
    pulls = {}  # for each element: the sum over its parts, but for the place of the atom
    for p in c.species:
        parts = [(rho, p.local_at), (late, p.density_at)]
        if p.core is not None:
            parts.append((potential_xc, p.core_at))
            if W is not None:
                parts.append((W, p.core_kinetic_at))
        pulls[p] = sum(np.conj(f) * shape(c.lengths)[c.shell] for f, shape in parts)

    def on(atom):
        y = pulls[c.kinds[atom]] * c.phases(c.places[atom])
        return -(y.imag @ c.G)  # the real part of -i y G is y.imag G

    return np.array(list(each(on, range(len(c.kinds)))))


def _projectors(p, states, weights):
    """[atom, direction] at one momentum: dE/dx = sum_n f_n <psi_n|B> D <B|psi_n>, with d<B|psi>/dx = <B| i(k+G) |psi>."""
    c, use = p.crystal, weights > 1e-12
    out = np.zeros((len(c.kinds), 3))
    psi = p.own(states[:, use] * np.sqrt(weights[use]))
    q = np.tile((p.m + p.k) @ c.reciprocal, (p.parts, 1)).T
    slope = p.twins.slope if p.twins else lambda x, y: y[:, None] * x
    slopes = [slope(psi, y) for y in q]
    for atoms, piece in p.projectors.of_atoms:
        B = piece.vectors(False)  # once for all: it may have to be made
        felt = piece.D @ p.projectors.shares(B, psi)
        owner = np.repeat(atoms, [p.projectors.counts[a] for a in atoms])
        for axis, x in enumerate(slopes):
            climb = p.projectors.shares(B, x)
            if c.real_matrix:
                # <B|i q psi> for the two halves of the projectors, B = real part + i imaginary part
                climb = np.concatenate([climb[len(owner) :], -climb[: len(owner)]])
            elif not p.twins:
                climb = 1j * climb
            each_one = (felt.conj() * climb).sum(axis=1).real.reshape(-1, len(owner)).sum(axis=0)
            np.add.at(out[:, axis], owner, -2 * each_one)
    return out


def _shells(p, states, weights, V, U):
    """The same for the shells with a Hubbard U, whose strengths are U."""
    use, U = weights > 1e-12, p.crystal.felt(p.spin, V, None, U)[2]
    return p.crystal.shells.slopes(p, states[:, use], weights[use], assembled(U, p.crystal.spinor))


def _symmetrise(c, F):
    """The average over the symmetries, each of which carries the atoms into each other."""
    out = np.zeros_like(F)
    back = np.linalg.inv(c.cell)
    for R, t in zip(c.rotations, c.shifts):
        moved = c.places @ R.T + t
        turn = (c.cell.T @ R @ back.T).T  # on row vectors in Cartesian coordinates
        for i, x in enumerate(moved):
            d = c.places - x
            j = int(np.argmin(np.abs(d - np.rint(d)).sum(axis=1)))
            out[j] += F[i] @ turn
    return out / len(c.rotations)


def _ions(c):
    z = np.array([p.z for p in c.kinds])
    eta = 2.8 / c.volume ** (1 / 3)
    near = 7.0 / eta
    n = np.ceil(near * np.linalg.norm(c.reciprocal, axis=1) / (2 * np.pi)).astype(int) + 1
    T = np.stack(np.meshgrid(*[np.arange(-x, x + 1) for x in n], indexing='ij'), -1).reshape(-1, 3) @ c.cell
    out = np.zeros((len(z), 3))
    for i in range(len(z)):
        apart = c.places[i] - c.places
        r = ((apart - np.rint(apart)) @ c.cell)[:, None] + T
        d = np.linalg.norm(r, axis=2)
        use = (d > 1e-8) & (d < near)
        d = np.where(use, d, 1.0)
        f = np.where(
            use, (erfc(eta * d) / d + 2 * eta / np.sqrt(np.pi) * np.exp(-((eta * d) ** 2))) / d**2, 0
        )
        out[i] = z[i] * (z[:, None, None] * f[..., None] * r).sum(axis=(0, 1))
    n = np.ceil(14 * eta * np.linalg.norm(c.cell, axis=1) / (2 * np.pi)).astype(int) + 1
    m = np.stack(np.meshgrid(*[np.arange(-x, x + 1) for x in n], indexing='ij'), -1).reshape(-1, 3)
    G = m @ c.reciprocal
    g2 = (G**2).sum(axis=1)
    m, G, g2 = m[g2 > 1e-10], G[g2 > 1e-10], g2[g2 > 1e-10]
    waves = np.exp(2j * np.pi * m @ c.places.T)
    S = waves @ z
    for i in range(len(z)):
        out[i] += (
            4
            * np.pi
            / c.volume
            * z[i]
            * ((np.exp(-g2 / (4 * eta**2)) / g2 * (waves[:, i] * S.conj()).imag) @ G)
        )
    return out
