"""How a crystal answers to light and to charges: the dielectric function from the reduced basis.

Light lifts an electron from a filled state n to an empty state m at nearly the same momentum k. In the reduced basis both are short lists of numbers,
the operator exp(-iGr) is one small matrix for each wave G that serves all momenta, and dH/dk is known exactly, with the part of the nonlocal
pseudopotential that programs with a plain momentum operator leave out. A fine mesh of momenta therefore costs little.

chi0(G, G', w) = 1/V sum_nmk rho(G) rho(G')* [1/(w - E + i eta) - 1/(w + E + i eta)]   with rho(G) = <n k| exp(-i(q + G)r) |m k + q>, E = E_m - E_n

For q -> 0 the entry for G = 0 is q . d with d = <n|dH/dk|m> / E, and the Coulomb repulsion 4 pi / q^2 cancels the q. In the random-phase approximation
eps(G, G') = 1 - v chi0, and what light feels is one over the entry (0, 0) of its inverse. The other G are the local fields.

Only one wedge of the zone is summed. The rest follows from the symmetries, which turn the three directions and the waves G at the same time."""

import math

import numpy as np
from scipy.special import erfc

TOGETHER = 40000  # transitions gathered before they join the spectrum: a few large matrix products are far faster than many small ones
ROOM = 3e8  # numbers in the matrices of the waves exp(-iGr), 1.2 GB; with more, fewer waves are used
LOST = 1e-4  # what a filled state may have outside the part of the basis for all of them
PARTS = 12  # into how many energies a transition is split at most
FULL = 1e-4  # an occupation this close to 0 or 1 counts as empty or full
SAME = 1e-6  # Hartree: closer states count as one level
WIDTH = 0.002  # Hartree: smearing of the Fermi level, about 0.05 eV


def cosets(rotations, shifts):
    """Lists of symmetries such that the sums over them, one after the other, are the sum over all: 2 + 2 + 2 + 2 + 3 turns instead of 48."""
    R, t = np.asarray(rotations), np.asarray(shifts)
    key = lambda r, s: (*r.ravel(), *(np.rint(s * 5040).astype(int) % 5040))  # noqa: E731
    number = {key(r, s): i for i, (r, s) in enumerate(zip(R, t))}
    # f(R x + t) for one and then the other
    product = np.array([[number[key(a @ b, a @ s + u)] for b, s in zip(R, t)] for a, u in zip(R, t)])

    def closed(some):
        while len(more := np.unique(product[np.ix_(some, some)])) > len(some):
            some = more
        return some

    group, steps = np.array([number[key(np.eye(3, dtype=int), np.zeros(3))]]), []
    while len(group) < len(R):
        larger = min((closed(np.append(group, i)) for i in set(range(len(R))) - set(group)), key=len)
        left, some = set(larger), []
        while left:
            some.append(min(left))
            left -= set(product[group, some[-1]])  # those of the group first, then this one
        steps.append(some)
        group = larger
    return steps


def transform(z, E):
    """int s_i(E') / (z - E') dE' for every z above the real axis and every point i of the ascending grid E. s_i is the triangle of area 1 that rises
    from the point before to i and falls to the next one. Sharp lines at the points instead would show up as a comb wherever the grid is coarser
    than the broadening."""
    h, u = np.diff(E), np.asarray(z)[:, None] - E
    whole = np.log(u[:, :-1] / u[:, 1:])  # int 1 / (z - E') over an interval
    rising = u[:, :-1] * whole / h - 1  # the same with a weight that goes from 0 to 1
    out = np.zeros(u.shape, complex)
    out[:, 1:] += rising
    out[:, :-1] += whole - rising
    area = np.zeros(len(E))
    area[1:] += h / 2
    area[:-1] += h / 2
    return out / area


def turns(crystal):
    """What the symmetries do to a direction, on columns (Cartesian), [symmetry, 3, 3]. The waves G turn in the same way, see Crystal.symmetrise."""
    return np.linalg.inv(crystal.cell) @ np.transpose(crystal.rotations, (0, 2, 1)) @ crystal.cell


def symmetric(crystal, tensor):
    """The part of a tensor [3, 3] that all symmetries leave alone."""
    R = turns(crystal)
    return np.einsum('rac,cd,rbd->ab', R, tensor, R) / len(R)


class Sea:
    """The filled states of a metal on a mesh of momenta.

    Few momenta of a mesh lie near the Fermi surface, and what is filled there depends on which. Inside its cell of the mesh every band therefore goes
    on linearly with its slope, and the occupation is the average over the cell.

    E: energies [momentum, band]; v: slopes [momentum, band, direction]; w: weights; states: how many are filled for each cell of the crystal;
    inside: points in a cell of the mesh, from its centre."""

    def __init__(self, E, v, w, states, inside):
        self.inside, low, high = inside, E.min() - 1, E.max() + 1
        while high - low > 1e-10:
            self.level = (low + high) / 2
            low, high = (
                (low, self.level) if w @ self.filled(E, v).sum(axis=1) > states else (self.level, high)
            )

    def _spread(self, E, v, function, far):
        """Averages of function((level - energy) / width) over the cells; far: its value where a band stays below the level all through the cell."""
        out = np.where(self.level > E, far, 0.0)
        reach = np.linalg.norm(v, axis=-1) * np.linalg.norm(self.inside, axis=1).max() + 6 * WIDTH
        near = np.abs(E - self.level) < reach
        x = (self.level - E[near][:, None] - v[near] @ self.inside.T) / WIDTH
        out[near] = function(x).mean(axis=1)
        return out

    def filled(self, E, v):
        """Occupations, 0 to 1."""
        return self._spread(E, v, lambda x: erfc(-x) / 2, 1.0)

    def edge(self, E, v):
        """Minus the slope of the occupation with the energy: large at the Fermi surface."""
        return self._spread(E, v, lambda x: np.exp(-np.minimum(x * x, 200)) / (np.sqrt(np.pi) * WIDTH), 0.0)


class Transitions:
    """The strengths of all transitions with q -> 0, as a spectrum [energy, a, b]. a and b: the directions x, y, z, and then the waves G.

    A transition counts with its energy times the difference of the occupations, which keeps two bands that touch at the Fermi level finite.

    basis: a Reduced with all bands that are wanted. filled: how many bands are filled, or for a metal Sea.filled. size: mesh of momenta. cutoff:
    |G|^2 / 2 of the local fields (Hartree), None without them. energies: an ascending grid that starts at 0; a transition between two of its points
    counts for both. drude: for a metal, the squares of the plasma frequencies of its free electrons [3, 3] (Hartree^2). tell: called
    with the share of the momenta that are done."""

    def __init__(
        self, basis, filled, size, energies, cutoff=None, drude=None, each=map, tell=lambda share: None
    ):
        self.basis, self.crystal, self.filled, self.drude = basis, basis.crystal, filled, drude
        self.energies, c = np.asarray(energies), basis.crystal
        self.m, self.waves = np.zeros((0, 3), int), None
        k, w = c.kpoints(size)
        k = basis.wedge(k)
        if cutoff is not None:
            self.home = self._home(k, each)
            room = ROOM / self.home.size / (1 if basis.real else 2)
            near = np.sort(c.g2)[: max(8, int(room))]
            self.m = c.m[(c.g2 > 1e-12) & (c.g2 / 2 <= min(cutoff, near[-1] / 2 + 1e-9))]
            self.waves = self._waves(each)
        edges = c.reciprocal / np.array(size)[:, None]  # of one cell of the mesh
        self.across = np.linalg.cholesky(
            symmetric(c, edges.T @ edges)
        )  # the same for all turns of the crystal
        self.k, self.levels = k, []  # levels: the energies of all states [momentum, band]
        count = 3 + len(self.m)
        self.strength = np.zeros((len(self.energies), count, count), complex)
        n = filled if isinstance(filled, int) else math.ceil(c.electrons / c.holds)
        many = max(1, TOGETHER // (n * (basis.bands - n)))
        for i in range(0, len(k), many):
            tell(i / len(k))
            now = np.arange(i, min(i + many, len(k)))
            parts = np.array_split(now, min(16, len(now)))
            found = [x for part in each(lambda j: self._at(k[j], w[j]), parts) for x in part]
            self.levels += [x[3] for x in found]
            self._gather(*(np.concatenate([x[i] for x in found]) for i in range(3)), each)
        self.levels = np.array(self.levels)
        self.strength *= c.holds / c.volume
        self._symmetrise()

    def _home(self, k, each):
        """The filled states of all momenta k need only a part of the basis: the directions [function, direction] in which those of some of them lie."""
        some = k[np.unique(np.linspace(0, len(k) - 1, 64).astype(int))]

        def low(q):
            return [y[:, : self._occupied(E, y, push)[0]] for E, _, y, push in self.basis.states(q)]

        found = [y for part in each(low, np.array_split(some, min(16, len(some)))) for y in part]
        u, s, _ = np.linalg.svd(np.concatenate(found, axis=1), full_matrices=False)
        return u[:, s > LOST]

    def _occupied(self, E, y, push):
        """(number of states that are not empty, of those that are full, difference of the occupations [state, state] or None for an insulator)."""
        if isinstance(self.filled, int):
            return self.filled, self.filled, None
        f = self.filled(E, np.einsum('fn,dfn->nd', y.conj(), push).real)
        n, first = np.count_nonzero(f > FULL), np.count_nonzero(f > 1 - FULL)
        return n, first, f[:n, None] - f[first:]

    def _waves(self, each):
        """<home| exp(-iGr) |basis> as one matrix [direction, G and function]."""
        b, n = self.basis, self.basis.basis.shape[1]
        single = np.float32 if b.real else np.complex64
        parts = b.basis.reshape(-1, len(b.m), n)
        homes, parts = (parts @ self.home).astype(single), parts.astype(single)
        low = b.m.min(axis=0) - np.abs(self.m).max(axis=0)
        shape = b.m.max(axis=0) + np.abs(self.m).max(axis=0) - low + 1
        where = np.full(shape, -1)
        where[tuple((b.m - low).T)] = np.arange(len(b.m))

        def one(G):  # u(m + G) next to u(m)
            to = where[tuple((b.m + G - low).T)]
            both = to >= 0
            return sum(h[both].conj().T @ x[to[both]] for h, x in zip(homes, parts))

        out = np.empty((homes.shape[2], len(self.m), n), single)
        for i, x in enumerate(each(one, self.m)):
            out[:, i] = x
        return out.reshape(len(out), -1)

    def _at(self, k, w):
        """For every momentum: (energies of its transitions, by how much these change within its cell of the mesh, their amplitudes
        [transition, a] times the root of the weight, the levels)."""
        found = []
        for E, e, y, push in self.basis.states(k):
            n, first, share = self._occupied(E, y, push)
            climb = np.einsum('fn,dfn->nd', y.conj(), push).real @ self.across
            wide = np.linalg.norm(climb[first:] - climb[:n, None], axis=-1)
            found.append((E, e, y, push, n, first, share, wide))
        if self.waves is not None:
            # one product for all momenta: the matrix is far larger than the memory next to the processor
            low = np.concatenate([x[2][:, : x[4]] for x in found], axis=1)
            low = (low.conj().T @ self.home).astype(self.waves.dtype)
            left = (low @ self.waves).reshape(len(low), len(self.m), -1)
        out, start = [], 0
        for (E, e, y, push, n, first, share, wide), weight in zip(found, w):
            low, high = y[:, :n].conj().T, y[:, first:]
            # where a transition is seen, and what turns dH/dk into r
            gap, plain = E[first:] - E[:n, None], e[first:] - e[:n, None]
            rho = np.empty((*gap.shape, self.strength.shape[1]), complex)
            for d in range(3):
                rho[:, :, d] = low @ push[d][:, first:]
            if self.waves is not None:
                part = left[start : start + n].reshape(n * len(self.m), -1) @ high
                rho[:, :, 3:] = part.reshape(n, len(self.m), -1).transpose(0, 2, 1)
                start += n
            if share is None:
                gap, plain, wide, rho = (
                    gap.ravel(),
                    plain.ravel(),
                    wide.ravel(),
                    rho.reshape(-1, rho.shape[2]),
                )
            else:
                some = (np.minimum(gap, plain) > SAME) & (share > FULL)
                gap, plain, wide, rho = gap[some], plain[some], wide[some], rho[some]
                weight = weight * share[some]
            root = np.sqrt(weight * gap)[:, None]
            rho[:, :3] *= root / plain[:, None]
            rho[:, 3:] *= root
            out.append((gap, wide, rho, E))
        return out

    def _gather(self, E, wide, rho, each):
        """Adds transitions to the spectrum. Each is spread evenly over the energies that it takes within its cell of the mesh, as if the bands went on
        in straight lines. Along the three edges of the cell it changes by a, b and c: an even spread over (a^2 + b^2 + c^2)^(1/2) has the same
        variance."""
        last = len(self.energies) - 2
        step = np.diff(self.energies)[np.clip(np.searchsorted(self.energies, E, side='right') - 1, 0, last)]
        wide = np.minimum(wide, E)
        parts = np.clip(np.ceil(wide / (2 * step)), 1, PARTS).astype(int)
        row = np.repeat(np.arange(len(E)), parts)
        number = np.arange(len(row)) - np.repeat(np.cumsum(parts) - parts, parts)
        spot = E[row] + wide[row] * ((number + 0.5) / parts[row] - 0.5)
        # the answer to a steady field, a sum over 1 / E^2, stays what it was: there the plain sum over the mesh is the better one
        weight = 1 / (E**2 * np.bincount(row, 1 / spot**2))[row]
        i = np.searchsorted(self.energies, spot, side='right') - 1
        keep = i <= last
        i, row, spot, weight = i[keep], row[keep], spot[keep], weight[keep]
        share = (spot - self.energies[i]) / (self.energies[i + 1] - self.energies[i])
        order = np.argsort(i, kind='stable')
        cuts = np.flatnonzero(np.diff(i[order])) + 1

        def one(some):
            x = rho[row[some]]
            y = x * weight[some, None]
            return y.T @ x.conj(), (y * share[some, None]).T @ x.conj()

        groups = [x for x in np.split(order, cuts) if len(x)]
        for some, (whole, part) in zip(groups, each(one, groups)):
            self.strength[i[some[0]]] += whole - part
            self.strength[i[some[0]] + 1] += part

    def _symmetrise(self):
        """The part of the strengths that every symmetry, and time running backwards, leave alone."""
        c, n = self.crystal, 3 + len(self.m)
        mine = c.index(self.m)
        place = np.full(len(c.m), -1)
        place[mine] = np.arange(3, n)
        turn = turns(c)

        def turned(S, i):
            """The strengths of the crystal that symmetry number i has turned."""
            to, phase = c.star[i]
            source, f = np.arange(n), np.ones(n, S.dtype)
            source[place[to[mine]]] = np.arange(3, n)  # f(G) goes to to[G], see Crystal.symmetrise
            f[3:] = phase[mine]
            f = f[source]
            S = S[:, source[:, None], source] * (f[:, None] * f.conj())
            S[:, :3] = turn[i] @ S[:, :3]
            S[:, :, :3] = S[:, :, :3] @ turn[i].T
            return S

        S = self.strength
        for step in cosets(c.rotations, c.shifts):
            S = sum(turned(S, i) for i in step) / len(step)
        # time running backwards: k -> -k, rho(G) -> rho(-G)*, d -> -d*
        flip = np.concatenate([[0, 1, 2], place[c.index(-self.m)]])
        sign = np.where(np.arange(n) < 3, -1, 1)
        self.strength = (S + S[:, flip[:, None], flip].conj() * (sign[:, None] * sign)) / 2

    # ---- answers
    def chi(self, w, eta, shift=0.0):
        """chi0 [frequency, a, b] at the frequencies w with the broadening eta, without the free electrons of a metal. shift: of all empty bands. It
        leaves <n|r|m>, and with it the amplitudes, as they are (Hartree)."""
        z, E = np.asarray(w) + 1j * eta, self.energies + shift
        grown = np.divide(E, self.energies, out=np.zeros(len(E)), where=self.energies > 0) if shift else 1.0
        # 1 / (z - E) - 1 / (z + E) = E / z (1 / (z - E) + 1 / (z + E))
        kernel = (transform(z, E) - transform(-z.conj(), E).conj()) * grown / z[:, None]
        S = self.strength
        return (kernel @ S.reshape(len(E), -1)).reshape(len(z), *S.shape[1:])

    def dielectric(self, w, eta, directions, shift=0.0):
        """For light with its field along each of the directions: (eps(w) with the local fields, without them), [direction, frequency]."""
        w = np.asarray(w)
        chi = self.chi(w, eta, shift)
        n = len(self.m)
        root = np.sqrt(4 * np.pi) / np.linalg.norm(self.m @ self.crystal.reciprocal, axis=1)
        # one over the entry (0, 0) of the inverse of eps: the head less what goes there and back by way of the other waves
        inner = np.eye(n) - root[:, None] * chi[:, 3:, 3:] * root
        there, back = (
            -np.sqrt(4 * np.pi) * chi[:, :3, 3:] * root,
            -np.sqrt(4 * np.pi) * root[:, None] * chi[:, 3:, :3],
        )
        head = np.eye(3) - 4 * np.pi * chi[:, :3, :3]
        if self.drude is not None:
            head = head - self.drude / (w * (w + 1j * eta))[:, None, None]
        full = head - there @ np.linalg.solve(inner, back) if n else head
        q = np.asarray(directions, float)
        q = q / np.linalg.norm(q, axis=1)[:, None]
        return tuple(np.einsum('da,wab,db->dw', q, x, q) for x in (full, head))
