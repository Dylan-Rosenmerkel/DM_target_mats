"""The topological class of an insulator without magnetism, with spin-orbit coupling, from the states in a reduced basis.

Two ways that know nothing of each other. In a crystal with an inversion centre: the parity of the filled states at the momenta that are their own opposite (Fu
and Kane, Phys. Rev. B 76, 045302 (2007)), which also gives the index Z4 (Khalaf et al., Phys. Rev. X 8, 031070 (2018)). In any crystal: how the centres of the
Wannier functions wind, see winding.py. The basis answers at any momentum at once, so the grid of the ground state need not hold those of the lines.

Energies are in Hartree here, but in eV in what parities() and wind() return."""

import functools
import itertools

import numpy as np

from .crystal import HARTREE
from .images import Images
from .lapack import lowest_eigenpairs
from .projectors import assembled, halves, joined, onto
from .scf import Momentum, lowest
from .winding import follow, index, places, planes_of

# of the spin-orbit coupling, for the question how much depends on it
STRENGTH = [0, 0.25, 0.5, 0.75, 1, 1.25, 1.5]
SAME = 2e-3 / HARTREE  # states closer than this are one level
LOST = 0.1  # functions of the basis that lie almost only beyond the cutoff at a momentum are left out there
NEAR = 20  # states on either side of the gap whose parities are looked at
KEPT = 4e8  # bytes: for solutions that symmetry or a line with more momenta may ask for again


class Filled:
    """The states of a reduced.Reduced at any momentum of the zone. filled: how many of them hold an electron."""

    def __init__(self, basis, filled):
        self.basis, self.crystal, self.filled = basis, basis.crystal, filled
        self.images = Images(self.crystal)
        size = 16 * basis.basis.shape[1] * (filled + 1)

        def solved(*q):
            H, _ = next(basis.at(np.array([q]) @ basis.crystal.reciprocal, slopes=False))
            return lowest_eigenpairs(H, filled + 1)

        self.solved = functools.lru_cache(int(KEPT / size) + 1)(solved)

    def at(self, k):
        """(gap above the filled states, the states in the basis, the symmetry that brings them to k) at the momentum k (fractions)."""
        q = np.round(self.basis.wedge(k)[0], 9)
        e, y = self.solved(*q.tolist())
        gap = np.diff(self.basis.energies(e, y, q @ self.crystal.reciprocal)[-2:])[0]
        turn, s, whole = self.images.between(q, np.asarray(k, float))
        return gap, y[:, : self.filled], (turn, s, *whole.tolist())

    def waves(self, y, way):
        """(plane waves, states) of what at() returns."""
        turn, s, *whole = way
        m, x = self.images.turned(self.basis.m, self.basis.basis @ y, turn, s)
        return (m - whole).astype(int), x

    def overlap(self, a, b):
        """<u_a|u_b> between two sets of states (states in the basis, symmetry)."""
        # the same symmetry for both changes nothing, and the functions of the basis are orthogonal
        if a[1] == b[1]:
            M = a[0].conj().T @ b[0]
            return M if a[1][1] > 0 else M.conj()
        (m, x), (n, y) = self.waves(*a), self.waves(*b)
        low = np.minimum(m.min(axis=0), n.min(axis=0))
        size = np.maximum(m.max(axis=0), n.max(axis=0)) - low + 1
        place = np.full(size.prod(), -1)
        place[np.ravel_multi_index((m - low).T, size)] = np.arange(len(m))
        at = place[np.ravel_multi_index((n - low).T, size)]
        both = at >= 0
        x, y = halves(x, len(m))[at[both]], halves(y, len(n))[both]
        return joined(x, self.filled).conj().T @ joined(y, self.filled)

    def line(self, momenta, along):
        """(centres, smallest gap, smallest overlap) on a closed line of momenta."""
        states = [self.at(k) for k in momenta]
        _, first, way = states[0]
        step = np.eye(3, dtype=int)[along]
        links = [self.overlap(a[1:], b[1:]) for a, b in itertools.pairwise(states)]
        links.append(self.overlap(states[-1][1:], (first, (*way[:2], *(way[2:] + step).tolist()))))
        centres, least = places(links)
        return centres, min(x[0] for x in states), least


def wind(basis, filled, *, layer, spacing, each=map, tell=lambda i, planes: None):
    """The entries `planes` and `nu_flow` of the results. layer: the direction with empty space of a single layer, or None. spacing: the first step along a
    line, 1/bohr. tell: called before each plane with its number and the planes so far."""
    states, out = Filled(basis, filled), []

    def centres(lines, along):
        found = list(each(lambda k: states.line(k, along), lines))
        return [x[0] for x in found], [x[1] * HARTREE for x in found], [x[2] for x in found]

    for i, (axis, value) in enumerate(planes_of(layer)):
        tell(i, out)
        out.append(follow(centres, basis.crystal.reciprocal, axis, value, spacing))
    return {'planes': out, 'nu_flow': index(out, layer is not None)}


class Parities:
    """Which states are even and which are odd at a momentum q (fractions, 2q whole numbers) when the crystal is turned inside out at `centre` (fractions).

    The functions of the basis have the plane waves of all momenta, which do not go into each other under the inversion at one of them. Only those below the
    cutoff at q are used here: the energies are then those of a calculation at q, with all their symmetries."""

    def __init__(self, basis, filled, q, centre):
        self.filled = filled
        c, p = basis.crystal, Momentum(basis.crystal, q)
        row = np.full(len(c.m) + 1, -1)  # the last entry answers for waves that are not in the list
        row[c.index(basis.m)] = np.arange(len(basis.m))
        own = row[c.index(p.m)]
        u = joined(halves(basis.basis, len(basis.m))[own], basis.basis.shape[1])
        x, share, _ = np.linalg.svd(u, full_matrices=False)
        x = x[:, share > LOST]
        p.set(basis.V, basis.W, shells=basis.U)
        self.H = dagger(x) @ p.double(np.asfortranarray(x))
        if basis.fock is not None:
            turn = dagger(u) @ x
            self.H = self.H + dagger(turn) @ basis.exchanged(q @ c.reciprocal) @ turn
        # a wave exp(i(m + q)r) at 2 * centre - r is exp(-i(m + q)r), the one with -m - 2q, times a phase
        row[:] = -1
        row[c.index(p.m)] = np.arange(len(p.m))
        there = row[c.index(-p.m - np.rint(2 * q).astype(int))]
        phase = np.exp(-4j * np.pi * ((p.m + q) @ centre))[:, None]
        self.P = dagger(x) @ joined(phase * halves(x, len(p.m))[there], x.shape[1])
        # what the spin-orbit coupling adds to the matrix
        B, D = basis.projectors(q, shells=False)
        plain = [k.strengths(l) for k, l, _, _ in basis.sets for a in c.kinds if a is k]
        b = onto(B[own], x)
        self.coupling = dagger(b) @ (D - np.kron(np.eye(2), assembled(plain, False))) @ b

    def __call__(self, strength):
        """(energies, parity of each, number of odd filled states, how close those parities are to 1 or -1), for this multiple of the spin-orbit coupling."""
        n = self.filled
        e, y = lowest_eigenpairs(self.H + (strength - 1) * self.coupling, n + NEAR)
        pure = np.linalg.eigvals(y[:, :n].conj().T @ self.P @ y[:, :n])
        parity, ends = np.zeros(len(e)), [0, *(np.flatnonzero(np.diff(e) > SAME) + 1), len(e)]
        for a, b in itertools.pairwise(ends):  # states of equal energy are mixed: sort them out together
            Q = y[:, a:b].conj().T @ self.P @ y[:, a:b]
            parity[a:b] = np.linalg.eigvalsh((Q + Q.conj().T) / 2)
        return e, np.sign(parity), round((n - pure.real.sum()) / 2), float(np.abs(pure).min())

    def results(self):
        """The entry of this momentum in the results."""
        n, (e, parity, odd, pure) = self.filled, self(1)
        e = e * HARTREE
        # the smallest shift that would exchange a filled and an empty pair of opposite parity, and so change the sign of this momentum
        pairs = itertools.product(range(max(0, n - NEAR), n, 2), range(n, len(e), 2))
        flip = [e[j] - e[i] for i, j in pairs if parity[i] != parity[j]]
        sweep = [(a[0][n] - a[0][n - 1], a[2]) for a in map(self, STRENGTH)]
        return {
            'odd': odd,
            'sign': _sign(odd),
            'pure': pure,
            'gap': float(e[n] - e[n - 1]),
            'flip': float(min(flip)) if flip else None,
            'levels': [
                [float(e[i] - e[n - 1]), int(parity[i])] for i in range(max(0, n - 8), min(len(e), n + 8), 2)
            ],
            'sweep': [[float(gap * HARTREE), odd] for gap, odd in sweep],
        }


def dagger(x):
    return x.conj().T


def _sign(odd):
    """The product of the parities of all filled pairs."""
    return -1 if (odd // 2) % 2 else 1


def _product(signs):
    return int(np.prod(signs) < 0)


def opposite(layer):
    """The momenta (fractions) that are their own opposite, in the plane of a layer or in the whole zone."""
    return np.array(list(itertools.product(*[(0,) if i == layer else (0, 0.5) for i in range(3)])))


def exact(crystal, r, k, bands, each=map):
    """[(plane waves, states)] at the momenta k in the potential of the ground state r, without exact exchange."""

    def solve(q):
        p = Momentum(crystal, q)
        p.set(r['V'], r['W'], shells=r['U'])
        return p.m, lowest(p, bands, tol=1e-5)[1][:, :bands]

    return list(each(solve, k))


def parities(basis, filled, layer, each=map):
    """The entries of the results that follow from the parities: `points` for the momenta with k = -k, `nu`, `z4`, `strength` and `nu_strength`.

    The parities count for the same centre of inversion at all these momenta, the origin. A symmetry x -> R x + t that leads from q in the wedge to k moves the
    centre as well: a state at k is even under the inversion at the origin if the one at q is even under the inversion at t. In diamond this makes a
    difference, where a symmetry can take the middle of one bond to that of another."""
    images, k, crystal = Images(basis.crystal), opposite(layer), basis.crystal
    q, kinds, kind = np.round(basis.wedge(k), 9), {}, []
    for a, b in zip(q, k):
        t = crystal.shifts[images.between(a, b)[0]]
        same = np.concatenate(
            [2 * t, [2 * a @ t]]
        )  # inversions at places with the same numbers do the same to a state
        name = *a.tolist(), *np.round(same - np.floor(same + 1e-6), 5).tolist()
        kind.append(kinds.setdefault(name, (len(kinds), a, t))[0])
    found = list(each(lambda x: Parities(basis, filled, *x[1:]).results(), kinds.values()))
    points = [{**found[i], 'k': x.tolist(), 'kind': i} for x, i in zip(k, kind)]
    out = {'points': points, 'strength': STRENGTH, 'nu': [_product([p['sign'] for p in points])]}
    if layer is None:
        out['nu'] += [_product([p['sign'] for p in points if p['k'][i] == 0.5]) for i in range(3)]
        out['z4'] = round(sum(filled - 2 * p['odd'] for p in points) / 4) % 4
    signs = [[_sign(p['sweep'][i][1]) for p in points] for i in range(len(STRENGTH))]
    out['nu_strength'] = [_product(s) for s in signs]
    return out
