"""How charge can move through a crystal: how many states there are at every energy, and how fast they are, on a mesh far denser than a density needs.

The mesh starts with points at most `reach` apart, those that symmetry leaves. Around each of them the bands come from a small Hamiltonian: the states
near the wanted energies, coupled to each other exactly and to all others in second order (Loewdin). That costs next to nothing, so the cell of a
point is cut again and again where its bands come close to a band edge or to the Fermi level.

GPAW (engines/gpaw_transport.py) and the built-in engine (nearby.py) share this file. They differ only in how they find the bands around a momentum.
Atomic units. A momentum is a point k in fractions of the reciprocal vectors plus a short Cartesian step q."""

from typing import NamedTuple

import numpy as np

HARTREE = 27.211386245988
PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))
MARGIN = 15 / HARTREE  # states this far beyond the window enter the bands around a point exactly
BIN = 0.0005 / HARTREE  # of the curves over the energy
STEEP = 0.7 / 0.1  # 1/2m of a light band, with m = 0.07: how fast a band may bend away from its slope
FEW = 256  # momenta that are solved in one go


def dagger(x):
    """Hermitian conjugate of a stack of matrices."""
    return np.ascontiguousarray(x.conj().swapaxes(-1, -2))


def diagonalise(H, S=None):
    """Energies and states of a stack of matrices. S: the overlaps of the functions, if they are not orthonormal."""
    if S is None:
        return np.linalg.eigh(H)
    L = np.linalg.inv(np.linalg.cholesky(S))
    R = dagger(L)
    e, c = np.linalg.eigh(L @ H @ R)
    return e, R @ c


def damped(gap, mix, size):
    """1 / gap of second-order perturbation theory. States that mix within a cell of this size are not perturbations of each other: their term is
    damped. mix: the couplings [direction, ...]."""
    return gap / (gap**2 + (np.abs(mix) ** 2).sum(axis=0) * size**2 + 1e-12)


class Window(NamedTuple):
    """The energies that matter."""

    low: float
    high: float

    def near(self, e):
        """Numbers of the states that a small Hamiltonian treats exactly."""
        return np.flatnonzero((e > self.low - MARGIN) & (e < self.high + MARGIN))

    def bands(self, H, S, second, size=None):
        """(number of bands below the window, energies, velocities, curvatures), all energies, all states.

        H, S: matrices with their slopes, [1 + 3, point, state, state]. second(states, energies): the second derivatives of H - e S between them, in the
        order PAIRS. size: of the cell around a point (1/bohr); without it the curvatures are left out."""
        every, c = diagonalise(H[0], S[0])
        first, last = int((every < self.low).all(axis=0).sum()), int((every < self.high).any(axis=0).sum())
        e, w = every[:, first:last], np.ascontiguousarray(c[:, :, first:last])
        change = [H[1 + x] @ w - (S[1 + x] @ w) * e[:, None, :] for x in range(3)]
        v = np.array([(w.conj() * y).sum(axis=1).real for y in change]).transpose(1, 2, 0)
        if size is None:
            return (first, e, v), every, c
        mix = np.array([dagger(c) @ y for y in change])  # [direction, point, any state, band]
        weight = damped(e[:, None, :] - every[:, :, None], mix, size)
        own = np.array([(w.conj() * (S[1 + x] @ w)).sum(axis=1).real for x in range(3)]).transpose(1, 2, 0)
        bend = np.zeros((*e.shape, 3, 3))
        for (a, b), y in zip(PAIRS, second(w, e)):
            more = 2 * (mix[a].conj() * mix[b] * weight).sum(axis=1).real
            bend[..., a, b] = bend[..., b, a] = y + more - v[..., a] * own[..., b] - v[..., b] * own[..., a]
        return (first, e, v, bend), every, c


class Around:
    """The bands around one momentum from a few states: H = E + q.A + qq.B/2 and S = 1 + q.a + qq.b/2.

    every: the energies of all states there. near: which of them make up the small Hamiltonian. A, a: slopes of H and S [direction, any state, near
    state]. B, b: second derivatives between the near states [direction, direction, state, state]. size: of the cell (1/bohr)."""

    def __init__(self, window, every, near, slopes, seconds, size):
        self.window, self.lower = window, int(near[0])  # the bands below these states
        far = np.setdiff1d(np.arange(len(every)), near)
        e, (A, a), (B, b) = every[near], slopes, seconds
        mix = A[:, far] - a[:, far] * e  # coupling to the other states, at the energy of the near one
        weight = damped(e - every[far, None], mix, size)
        B = B.copy()
        for x, y in PAIRS:
            u = mix[x].conj().T @ (mix[y] * weight) / 2 + (mix[x] * weight).conj().T @ mix[y] / 2
            B[x, y] += u + u.conj().T
            B[y, x] = B[x, y]
        self.zero = np.diag(e).astype(complex), np.eye(len(e), dtype=complex)
        self.one, self.two = (A[:, near], a[:, near]), (B, b)

    def solve(self, q, size):
        """At the steps q: the number of bands below the window, energies [point, band], velocities and curvatures."""
        out = []
        for zero, one, two in zip(self.zero, self.one, self.two):
            slope = np.tensordot(q, two, axes=(1, 0))  # [point, direction, state, state]
            value = zero + np.tensordot(q, one, axes=(1, 0)) + (slope * q[:, :, None, None]).sum(axis=1) / 2
            out.append(np.array([value] + [one[x] + slope[:, x] for x in range(3)]))
        first, *found = self.window.bands(*out, self.second, size)[0]
        return self.lower + first, *found

    def second(self, w, e):
        B, b = self.two
        return [
            (w.conj() * (B[x, y] @ w)).sum(axis=1).real - e * (w.conj() * (b[x, y] @ w)).sum(axis=1).real
            for x, y in PAIRS
        ]


class Zone:
    """The momenta of a crystal.

    reciprocal: its vectors as rows (1/bohr). grid: points along each of them for which the bands are known, the first at zero. start: those that
    symmetry leaves (fractions). turns: the symmetries, time reversal among them, which take k to k @ turn.T. flat: the direction across the vacuum of a
    single layer, in which nothing moves."""

    def __init__(self, reciprocal, grid, start, turns, flat=None):
        self.reciprocal, self.grid, self.start = np.asarray(reciprocal), np.array(grid), np.asarray(start)
        self.turns, self.flat = [np.asarray(u) for u in turns], flat
        self.free = np.arange(3) != flat
        self.length = np.linalg.norm(self.reciprocal, axis=1)

    def stencil(self, n, grid):
        """The points of an n times finer mesh that are closest to the origin of the mesh 1/grid, as fractions, and their weights (sum 1)."""

        def box(steps):
            some = [steps if x else [0] for x in self.free]
            return np.stack(np.meshgrid(*some, indexing='ij'), -1).reshape(-1, 3)

        i, near = box(np.arange(-n, n + 1)), box([-1, 0, 1])
        d = np.linalg.norm(((i[:, None] / n - near[None]) / grid) @ self.reciprocal, axis=2)
        own = np.linalg.norm((i / n / grid) @ self.reciprocal, axis=1)
        keep = own < d.min(axis=1) + 1e-9
        w = 1 / (d[keep] < own[keep, None] + 1e-9).sum(axis=1)
        return i[keep] / n / grid, w / w.sum()

    def cell(self):
        """Centre, corners and faces of what belongs to one point of the grid (1/bohr)."""
        return self.stencil(2, self.grid)[0] @ self.reciprocal

    def regions(self, mesh):
        """The points of a finer mesh that symmetry leaves, each one as a step from a point of `start`: (number of that point, step in fractions,
        weight)."""
        grid = np.stack(np.meshgrid(*[np.arange(n) for n in mesh], indexing='ij'), -1).reshape(-1, 3)
        label = np.ravel_multi_index(grid.T, mesh)
        for u in self.turns:
            x = grid / mesh @ u.T * mesh
            if np.abs(x - np.rint(x)).max() < 1e-6:  # the mesh has the symmetry
                label = np.minimum(label, np.ravel_multi_index((np.rint(x).astype(int) % mesh).T, mesh))
        points, weights = np.unique(label, return_counts=True)
        points, weights = grid[points] / mesh, weights / len(grid)
        # a corner of the skewed cell can be closer to a neighbour
        centre = np.rint(points * self.grid) / self.grid
        some = [[-1, 0, 1] if x else [0] for x in self.free]
        around = np.stack(np.meshgrid(*some, indexing='ij'), -1).reshape(-1, 3) / self.grid
        d = np.linalg.norm((points[:, None] - centre[:, None] - around[None]) @ self.reciprocal, axis=2)
        centre = centre + around[np.argmin(d, axis=1)]
        home, offset = np.zeros(len(points), int) - 1, np.zeros_like(points)
        for u in self.turns:
            x = centre @ u.T  # u turns this point into one of the irreducible ones
            d = np.abs((x[:, None] - self.start[None] + 0.5) % 1 - 0.5).max(axis=2)
            i = np.argmin(d, axis=1)
            use = (d[np.arange(len(x)), i] < 1e-6) & (home < 0)
            home[use], offset[use] = i[use], ((points - centre) @ u.T)[use]
        assert (home >= 0).all(), 'a point without a partner on the grid of the electron cycle'
        return home, offset, weights

    def keep(self, k):
        """The symmetries that leave the momentum k (fractions) where it is."""
        return [u for u in self.turns if np.abs((k @ u.T - k + 0.5) % 1 - 0.5).max() < 1e-6]


class Flow:
    """Counts the states of all bands in the window and the squares of their velocities.

    around(i, spin): an object for the point number i of the zone with solve(q, size), the bands at some steps q from there as Around.solve() gives
    them, and model(q, size), the same for one step together with an Around. near: energies at which the mesh is refined, the Fermi level of a metal
    or the two edges of a gap. filled: number of filled bands of each spin direction where there is a gap, else None. holds: electrons in a state.
    joined: with spin-orbit coupling two bands with one energy count as one. reach: so far a point may speak for its surroundings, spacing: of the first mesh
    that counts (1/bohr). finer: how close to an energy of `near` the mesh is refined 3 and 6 times (Hartree)."""

    def __init__(self, zone, window, around, near, *, filled, spins, holds, joined, reach, spacing, finer):
        self.zone, self.window, self.around, self.near = zone, window, around, near
        self.filled, self.spins, self.holds, self.joined = filled, spins, holds, joined
        self.metal = filled is None
        self.channels = (0,) if self.metal else (0, 1)  # filled bands (or those of a metal), empty bands
        self.bins = int((window.high - window.low) / BIN) + 1
        steps = [
            max(1, 2 * int(np.ceil((b / n / reach - 1) / 2)) + 1) if x else 1
            for x, n, b in zip(zone.free, zone.grid, zone.length)
        ]
        self.mesh = zone.grid * steps
        home, offset, weights = zone.regions(self.mesh)
        # ---- every cell is cut, then those near an edge
        self.rough = max(1, int(np.ceil((zone.length / self.mesh)[zone.free].max() / spacing - 1e-9)))
        reach = np.linalg.norm(zone.stencil(2, self.mesh * self.rough * 3)[0] @ zone.reciprocal, axis=1).max()
        self.split = [self.rough, 3] + ([2] if not self.metal and reach > 0.006 else [])
        self.finer = [1e9, *finer][: len(self.split)]
        meshes = [self.mesh * np.prod(self.split[:n], dtype=int) for n in range(len(self.split) + 1)]
        self.fine = [zone.stencil(4, m) for m in meshes]
        # the edges of the cell of a point
        self.corner = [zone.stencil(2, m)[0] @ zone.reciprocal for m in meshes]
        self.parts = [zone.stencil(s, m) for s, m in zip(self.split, meshes)]
        self.work = [
            (i, s, x, y)
            for s in range(spins)
            for i in range(len(zone.start))
            for x, y in zip(offset[home == i], weights[home == i])
        ]

    def share(self, rank, size):
        """Numbers of the regions for one of several processes: all around one point if there are enough of them."""
        n = len(self.zone.start)
        if n * self.spins >= 4 * size:
            return [j for j, (i, s, _, _) in enumerate(self.work) if (s * n + i) % size == rank]
        return list(range(rank, len(self.work), size))

    def count(self, some, tell=lambda step: None):
        """The states of the regions with these numbers, as one row of numbers. The rows of all processes together are the result."""
        found, last, k = Count(self), None, None
        for step, n in enumerate(some):
            i, spin, x, weight = self.work[n]
            tell(step)
            if last != (i, spin):
                k, last = self.around(i, spin), (i, spin)
            self._settle(found, k, self.work[n])
        return found.row()

    def _settle(self, found, k, region):
        """Counts the states in the cell of one point of the mesh; near an edge it goes on with a finer mesh."""
        zone, (i, spin, x, weight) = self.zone, region
        own = zone.keep(zone.start[i] + x)
        q, w = np.zeros((1, 3)), np.array([weight])
        here, around = k.model(x @ zone.reciprocal, np.linalg.norm(self.corner[0], axis=1).max())
        for level in range(len(self.split) + 1):
            size, again = np.linalg.norm(self.corner[level], axis=1).max(), []
            for n in range(0, len(q), FEW):
                p, y = q[n : n + FEW], w[n : n + FEW]
                bands = here if level == 0 else around.solve(p @ zone.reciprocal, size)
                found.evaluated += len(p)
                found.look_at_edges(i, spin, x + p, bands)
                split = self._cut(level, bands, size) if level < len(self.split) else np.zeros(len(p), bool)
                found.deposit(level, y, spin, bands, ~split)
                if split.any():
                    o, z = self.parts[level]
                    again.append(
                        ((p[split][:, None] + o[None]).reshape(-1, 3), (y[split][:, None] * z[None]).ravel())
                    )
            if not again:
                break
            q, w = self._merged(*(np.concatenate(x) for x in zip(*again)), own)

    def _cut(self, level, bands, size):
        """Which cells are cut again: those whose bands may reach an energy where the mesh has to be finer."""
        _, e, v, _ = bands
        split = np.full(len(e), level == 0 and self.rough > 1)
        if e.shape[1]:
            reach = np.abs(v @ self.corner[level].T).max(axis=2) + STEEP * size**2
            for z in self.near:
                split |= (np.abs(e - z) < reach + self.finer[level]).any(axis=1)
        return split

    def _merged(self, q, w, own):
        """Points that the symmetries of k turn into each other become one."""
        whole = 2 * self.mesh * np.prod(self.split, dtype=int)
        image = np.rint(np.array([q @ u.T for u in own]) * whole).astype(int)
        size = np.abs(image).max() + 1
        code = (
            ((image[..., 0] + size) * (2 * size) + image[..., 1] + size) * (2 * size) + image[..., 2] + size
        )
        _, first, back = np.unique(code.max(axis=0), return_index=True, return_inverse=True)
        return q[first], np.bincount(back.ravel(), w)

    # ---- the answer
    def result(self, rows):
        """What a page of Studio shows, from the rows of count() of all processes. Energies in eV."""
        rows = np.asarray(rows)
        size = 14 * self.bins
        total = self._with_symmetry(rows[:, :size].sum(axis=0).reshape(2, 7, self.bins))
        below, evaluated = rows[:, size : size + 2].sum(axis=0)
        edges = rows[:, size + 2 :].reshape(len(rows), 2, 6)
        out = {
            'metal': self.metal,
            'below': float(below),
            'step': BIN * HARTREE,
            'mesh': self.mesh.tolist(),
            'points': int(evaluated),
        }
        if self.metal:
            fermi = self.near[0]
            return {**out, 'fermi': fermi * HARTREE, 'parts': [self._part(total[0], fermi)]}
        # the highest filled, the lowest empty state
        top, bottom = (self._extremum(edges[:, c], c) for c in (0, 1))
        return {
            **out,
            'gap': (bottom['energy'] - top['energy']) * HARTREE,
            'valence': {**top, 'energy': top['energy'] * HARTREE},
            'conduction': {**bottom, 'energy': bottom['energy'] * HARTREE},
            'parts': [self._part(total[0], top['energy']), self._part(total[1], bottom['energy'])],
        }

    def _with_symmetry(self, total):
        """The tensor of the velocities has the symmetry of the crystal."""
        back = np.linalg.inv(self.zone.reciprocal)
        turn = [back @ u.T @ self.zone.reciprocal for u in self.zone.turns]  # for Cartesian rows
        for channel in range(2):
            m = np.zeros((3, 3, self.bins))
            for n, (a, b) in enumerate(PAIRS):
                m[a, b] = m[b, a] = total[channel, 1 + n]
            m = sum(np.einsum('ca,db,cde->abe', u, u, m) for u in turn) / len(turn)
            total[channel, 1:] = [m[a, b] for a, b in PAIRS]
        return total

    def _part(self, curves, zero):
        """The part of the spectrum that is not empty; energies are measured from `zero`."""
        use = np.flatnonzero(curves[0])
        a, b = (use[0], use[-1] + 1) if len(use) else (0, 1)

        def short(y):
            return [float(f'{x:.5g}') for x in y[a:b] / BIN]

        return {
            'start': float((self.window.low + a * BIN - zero) * HARTREE),
            'dos': short(curves[0]),
            'v2': [short(y) for y in curves[1:]],
        }

    def _extremum(self, found, channel):
        """The highest filled or lowest empty state: energy, place, how many equal places there are, and its masses. found: of every process."""
        zone, sign = self.zone, 1 if channel else -1
        _, i, spin, *q = found[np.argmin(sign * found[:, 0])]
        i, q = int(i), np.array(q) @ zone.reciprocal
        k, n = self.around(i, int(spin)), self.filled[int(spin)] - 1 + channel

        def band(q):
            first, e, v, bend = k.solve(q[None], 1e-3)
            return e[0], v[0, n - first], bend[0, n - first], n - first

        e, v, m, own = band(q)
        a, b = (own - n % 2, own - n % 2 + 2) if self.joined else (own, own + 1)
        others = np.delete(e, range(max(0, a), b))
        mass = None
        if not len(others) or np.abs(others - e[own]).min() > 0.004 / HARTREE:  # no other band touches it
            # the directions in which the electrons can move
            plane = np.linalg.qr(zone.reciprocal[zone.free].T)[0].T
            for _ in range(6):  # Newton steps to the extremum itself
                _, v, m, _ = band(q)
                m = plane @ m @ plane.T
                if np.linalg.eigvalsh(sign * m)[0] <= 0:
                    break
                move = np.linalg.solve(m, plane @ v) @ plane
                q = q - move * min(1, 0.02 / max(np.linalg.norm(move), 1e-12))
            e, _, m, own = band(q)
            bend = np.linalg.eigvalsh(sign * plane @ m @ plane.T)
            mass = sorted((1 / bend).tolist()) if (bend > 0).all() else None
        place = zone.start[i] + q @ np.linalg.inv(zone.reciprocal)
        star = []
        for u in zone.turns:
            x = place @ u.T
            if not any(np.abs((x - y + 0.5) % 1 - 0.5).max() < 2e-3 for y in star):
                star.append(x)
        return {
            'energy': float(e[own]),
            'k': np.round((place + 0.5) % 1 - 0.5, 4).tolist(),
            'valleys': len(star),
            'masses': mass,
        }


class Count:
    """What one process has found."""

    def __init__(self, flow):
        self.flow, self.below, self.evaluated = flow, 0.0, 0
        # states and the products of the velocities in the order PAIRS
        self.total = np.zeros((2, 7, flow.bins))
        self.extreme = [(-np.inf, 0, 0, 0, 0, 0), (np.inf, 0, 0, 0, 0, 0)]  # energy, point, spin, step

    def row(self):
        """Everything as one row of numbers."""
        ends = [(x if np.isfinite(x) else np.sign(x) * 1e9, *rest) for x, *rest in self.extreme]
        return np.concatenate([self.total.ravel(), [self.below, self.evaluated], np.ravel(ends)])

    def look_at_edges(self, i, spin, places, bands):
        """Remembers the highest filled and the lowest empty state. places: of these bands, as steps from the point i (fractions)."""
        flow, (first, e, _, _) = self.flow, bands
        for channel in () if flow.metal else (0, 1):
            a = flow.filled[spin] - 1 + channel - first
            if 0 <= a < e.shape[1]:
                b = int(np.argmin(e[:, a])) if channel else int(np.argmax(e[:, a]))
                best = self.extreme[channel][0]
                if (e[b, a] < best) if channel else (e[b, a] > best):
                    self.extreme[channel] = (float(e[b, a]), i, spin, *places[b])

    def deposit(self, level, w, spin, bands, use):
        """Spreads every state of the cells `use` over the cell of its point, with the energy quadratic in q and the velocity linear. w: their weights."""
        flow, (first, *parts) = self.flow, bands
        w, (e, v, bend) = w[use], (x[use] for x in parts)
        shift, share = flow.fine[level][0] @ flow.zone.reciprocal, flow.fine[level][1]
        move = bend @ shift.T  # [point, band, direction, part of the cell]
        x = (e[..., None] + v @ shift.T + (move * shift.T).sum(axis=2) / 2 - flow.window.low) / BIN
        v = v[..., None] + move
        y = np.broadcast_to(w[:, None, None] * share * flow.holds, x.shape)
        self.below += first * w.sum() * flow.holds + y[x < 0].sum()
        band = np.broadcast_to((first + np.arange(e.shape[1]))[None, :, None], x.shape)
        tensor = [np.ones(x.shape)] + [v[:, :, a] * v[:, :, b] for a, b in PAIRS]
        inside = (x >= 0) & (x < flow.bins - 1)
        for channel in flow.channels:
            mine = inside if flow.metal else inside & ((band < flow.filled[spin]) == (channel == 0))
            low = x[mine].astype(int)
            part = x[mine] - low
            for c, z in enumerate(tensor):
                z = z[mine] * y[mine]  # noqa: PLW2901
                self.total[channel, c] += np.bincount(low, z * (1 - part), flow.bins) + np.bincount(
                    low + 1, z * part, flow.bins
                )
