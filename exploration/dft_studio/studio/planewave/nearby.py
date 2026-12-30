"""The bands around single momenta from the reduced basis, in the form that flow.py counts."""

import numpy as np

from .flow import Around, Flow, Window, Zone, dagger

STEP = 1e-3  # of the radius of the zone: for the second derivatives, from the exact slopes on both sides. Error about 1e-6


class Nearby:
    """basis: a reduced.Reduced. window: a flow.Window. k: the momentum (fractions)."""

    def __init__(self, basis, window, k):
        self.basis, self.window, self.k = basis, window, np.asarray(k)
        self.reciprocal = basis.crystal.reciprocal
        self.back = np.linalg.inv(self.reciprocal)

    def _slopes(self, places, w):
        """dH/dk w [place, direction, function, state] at some momenta (Cartesian)."""
        return np.array([push(w) for _, push in self.basis.at(places, True)])

    def model(self, q, size):
        """(the bands k + q, an Around for the momenta near it). q: one step (1/bohr)."""
        x, turn = self.basis.wedge(self.k + q @ self.back, turns=True)
        x, turn = (
            x[0] @ self.reciprocal,
            self.back @ turn[0] @ self.reciprocal,
        )  # a step p from k + q is p @ turn there
        H, push = next(self.basis.at(x[None], True))
        every, y = np.linalg.eigh(H)
        near = self.window.near(every)
        w = y[:, near]
        A = np.tensordot(turn, dagger(y) @ push(w), axes=(1, 0))
        h = STEP * self.basis.radius
        beside = self._slopes(x + h * np.concatenate([np.eye(3), -np.eye(3)]), w)
        B = dagger(w) @ (beside[:3] - beside[3:]) / (2 * h)
        B = (B + dagger(B)) / 2
        B = np.einsum('ac,bd,cdij->abij', turn, turn, (B + B.swapaxes(0, 1)) / 2)
        around = Around(self.window, every, near, (A, 0 * A), (B, 0 * B), size)
        return around.solve(np.zeros((1, 3)), size), around

    def solve(self, q, size):
        """The bands at one step q [1, direction] from k."""
        return self.model(q[0], size)[0]


def movement(basis, near, beyond, filled, *, reach, spacing, finer, flat, each=map, cores=1, tell=print):
    """The states close to some energies, and their velocities: the numbers of flow.Flow.result().

    basis: a reduced.Reduced whose bands go as far as `beyond` above the highest of these energies. near: the Fermi level of a metal, or the edges of the
    gap. filled: number of filled bands, None for a metal. flat: the direction across the vacuum of a single layer. All in atomic units. tell: is called with
    the share that is done."""
    c = basis.crystal
    window = Window(near[0] - beyond, near[-1] + beyond)
    grid = np.maximum(np.ceil(np.linalg.norm(c.reciprocal, axis=1) / reach - 1e-9).astype(int), 1)
    if flat is not None:
        grid[flat] = 1
    start = c.kpoints(grid)[0]
    turns = [u.T for u in basis.wedge.turns]
    flow = Flow(
        Zone(c.reciprocal, grid, start, turns, flat),
        window,
        lambda i, spin: Nearby(basis, window, start[i]),
        near,
        filled=None if filled is None else [filled],
        spins=1,
        holds=c.holds,
        joined=c.spinor,
        reach=reach,
        spacing=spacing,
        finer=finer,
    )
    parts, done = max(1, min(cores, len(flow.work) // 4)), []

    def count(rank):
        def step(n):
            done.append(n)
            if rank == 0:
                tell(len(done) / len(flow.work))

        return flow.count(flow.share(rank, parts), step)

    return flow.result(list(each(count, range(parts))))
