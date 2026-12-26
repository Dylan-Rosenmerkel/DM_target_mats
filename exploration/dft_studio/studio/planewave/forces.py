"""Forces on the atoms at the end of a self-consistent cycle, Hartree per bohr. By Hellmann and Feynman only the parts of the energy that contain the
positions count: the local potential, the projectors, the charge of the inner electrons and the ions among themselves."""

import numpy as np
from scipy.special import erfc

from .scf import assembled, onto


def forces(crystal, result, each=map):
    """[atom, direction]. result: of scf.ground_state. each: works like map; one that runs in several threads makes use of several processors."""
    c, rho, parts_of = crystal, result['density'], result['energy_of']
    out = _ions(c) + result['pull']
    potential_xc = result['V'] - parts_of.local - parts_of.coulomb * rho  # of exchange and correlation
    # the density is not perfectly self-consistent: the free atoms carry the change of the potential with them
    late = result['V'] - result['V_used']
    for atom, (x, p) in enumerate(zip(c.places, c.kinds)):
        phase = np.exp(-2j * np.pi * c.m @ x)
        parts = [(rho, p.local_at), (late, p.density_at)]
        if p.core is not None:
            parts.append((potential_xc, p.core_at))
            if result['W'] is not None:
                parts.append((result['W'], p.core_kinetic_at))
        for f, shape in parts:
            # dE/dx = sum f*(G) shape(G) (-iG) exp(-iGx)
            y = np.conj(f) * shape(c.lengths)[c.shell] * phase
            out[atom] -= ((y * -1j) @ c.G).real
    out += _projectors(c, result, each)
    if c.shells:
        D = assembled(result['U'], c.spinor)
        weights = result['weights'][:, None] * result['occupations']
        for p, x, w in zip(result['points'], result['states'], weights):
            use = w > 1e-12
            out -= c.shells.slopes(p, x[:, use], w[use], D)
    if len(c.rotations) > 1:
        out = _symmetrise(c, out)
    return out - out.mean(axis=0)


def _projectors(c, result, each):
    """dE/dx of sum_n f_n <psi_n|B> D <B|psi_n>, with d<B|psi>/dx = <B| i(k+G) |psi>."""
    owner = np.repeat(np.arange(len(c.kinds)), [sum(2 * l + 1 for l in s.l) for s in c.kinds])
    count = len(owner)

    def of(p, states, weights):
        """[projector, direction], with spin-orbit coupling [spin and projector, direction]."""
        use = weights > 1e-12
        psi = p.own(states[:, use] * np.sqrt(weights[use]))
        q = np.tile((p.m + p.k) @ c.reciprocal, (p.parts, 1)).T
        shares = lambda x, first=0: onto(p.B[:, first : first + count], x)  # noqa: E731
        if (
            c.real_matrix
        ):  # the projectors are two halves, their real and their imaginary part, one after the other
            half = p.B.shape[1] // 2
            felt = [p.of_ions @ shares(psi, first) for first in (0, half)]
            climbs = [(shares(x, half), -shares(x)) for x in (y[:, None] * psi for y in q)]
            found = [sum((a * b).sum(axis=1) for a, b in zip(felt, climb)) for climb in climbs]
        else:
            felt = p.of_ions @ shares(psi)
            slope = p.twins.slope if p.twins else lambda x, y: 1j * y[:, None] * x
            found = [(felt.conj() * shares(slope(psi, y))).sum(axis=1).real for y in q]
        return -2 * np.array(found).T

    weights = result['weights'][:, None] * result['occupations']
    total = sum(each(of, result['points'], result['states'], weights)).reshape(-1, count, 3).sum(axis=0)
    out = np.zeros((len(c.kinds), 3))
    np.add.at(out, owner, total)
    return out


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
