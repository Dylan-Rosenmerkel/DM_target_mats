"""What a tunnelling microscope sees, from the single states of a slab. A job gets a copy of this file. Needs numpy and scipy.

Tersoff and Hamann (Phys. Rev. B 31, 805 (1985)): the current into a sharp tip is proportional to the density, at the place of the tip, of the
states between the Fermi energy and the voltage. A Microscope takes one state after the other and adds up two things on both sides of the
slab: for every voltage the density at all heights of the tip, and for one height the density at every energy.

Only the states in the irreducible part of the Brillouin zone come in. What the others would add follows from the symmetries of the slab, which are
put in at the end, in Fourier space, where any shift is exact."""

import numpy as np
from scipy.optimize import nnls
from scipy.special import erf

SOFT = 0.03  # eV: how sharply the window of a voltage ends
WIDTH = 0.08  # eV: least width of a level in the spectra
FINEST = 0.24  # A between the points of a picture
FROM = 2.0  # A above the outermost atom: from here on the waves are continued through the empty space
STEP = 0.05  # A along that way
KINETIC = 3.80998212  # hbar^2 / 2 m in eV A^2


def kernel(n, height, z):
    """Matrix that takes values on n even points along the cell height to the heights z: exact for waves that the points can hold."""
    g = np.fft.fftfreq(n, 1 / n)
    w = np.where((n % 2 == 0) & (g == -n / 2), 0.0, 1.0)  # the highest wave has no partner
    return (
        np.exp(2j * np.pi * np.outer(np.asarray(z) / height, g))
        * w
        @ np.exp(-2j * np.pi * np.outer(g, np.arange(n) / n))
    ).real.T / n


def region(steps):
    """The region of the plane that belongs to one point of a grid with these two steps (rows): integer vectors v (up to three) to the nearest
    neighbours and weights c, such that a function that runs evenly varies over the region with the variance sum of c (its change along v)^2."""
    I = np.array([(i, j) for i in range(-3, 4) for j in range(-3, 4) if (i, j) != (0, 0)])
    L = I @ steps
    o = np.lexsort((I[:, 1], I[:, 0], np.linalg.norm(L, axis=1).round(9)))
    one = o[0]
    two = next(i for i in o if abs(np.linalg.det(I[[one, i]])) > 0.5)
    sign = 1 if L[one] @ L[two] < 0 else -1
    v = np.array([I[one], I[two], I[one] + sign * I[two]])
    w = v @ steps
    # its corners lie as far from the point as from two neighbours; its second moments follow from the triangles between the point and its edges
    ring = np.concatenate([w, -w])
    ring = ring[np.argsort(np.arctan2(ring[:, 1], ring[:, 0]))]
    corners = [
        np.linalg.solve([p, q], [p @ p / 2, q @ q / 2]) for p, q in zip(ring, np.roll(ring, -1, axis=0))
    ]
    M, area = np.zeros((2, 2)), 0.0
    for p, q in zip(corners, np.roll(corners, -1, axis=0)):
        part = (p[0] * q[1] - p[1] * q[0]) / 2
        M += part / 12 * (np.outer(p, p) + np.outer(q, q) + np.outer(p + q, p + q))
        area += part
    M /= area
    rows = [(0, 0), (1, 1), (0, 1)]
    c, _ = nnls(np.array([[q[i] * q[j] for q in w] for i, j in rows]), np.array([M[i, j] for i, j in rows]))
    return v, c


def spreads(points, energies, grid, ways, cell):
    """How far the band of every state e[k, band] runs within the region of its k-point: half the range of energies (eV) that cover() takes.
    points: the irreducible ones in fractions, of an even grid[0] x grid[1] that contains zero."""
    n = np.array(grid[:2])
    v, c = region(2 * np.pi * np.linalg.inv(np.array(cell)[:2, :2]).T / n[:, None])
    k = np.rint(np.asarray(points)[:, :2] * n).astype(int)
    place = {}
    for i, q in enumerate(k):
        for R in [np.eye(2), *(np.array(w[0]) for w in ways or [])]:
            for x in (q / n @ R, -q / n @ R):
                place.setdefault(tuple(np.rint(x * n).astype(int) % n), i)
    out = np.zeros(energies.shape)
    for i, q in enumerate(k):
        for step, weight in zip(v, c):
            near = [place[x] for x in (tuple((q + step) % n), tuple((q - step) % n)) if x in place]
            if near:
                out[i] += weight * np.mean((energies[near] - energies[i]) ** 2, axis=0)
    return np.maximum((6 * out) ** 0.5, 0.01)


def scan(x, potential, levels, dense, *, ways, tell=print, **how):
    """A Microscope that has seen every state of a slab.

    x: cell and positions (A), momenta k (fractions) with their weight, energies e[k, spin, band] (eV), and waves(k, spin), which returns the plane waves
    [wave, 3] and the coefficients [band, component, wave], whose squares add up to one for each state. dense: the even grid of these momenta. tell: gets a
    line of text after each of them. The others are those of Microscope."""
    spins = range(x.e.shape[1])
    wide = [spreads(x.k, x.e[:, spin], dense, ways, x.cell) for spin in spins]
    z, scope = x.positions[:, 2], None
    for k in range(len(x.k)):
        for spin in spins:
            miller, c = x.waves(k, spin)
            if scope is None:  # enough points for the squares of the waves, at every momentum
                grid = [2 * (2 * int(n) + 3) for n in np.abs(miller[:, :2]).max(axis=0)]
                how |= {'points': grid, 'potential': potential, 'ways': ways}
                scope = Microscope(x.cell, z.min(), z.max(), levels, **how)
                scale = grid[0] * grid[1] / abs(np.linalg.det(x.cell)) ** 0.5
            low, high = miller[:, 2].min(), miller[:, 2].max()
            up = np.exp(2j * np.pi * np.outer(np.arange(low, high + 1), scope.z / x.cell[2, 2]))
            for n, e in enumerate(x.e[k, spin]):
                if not scope.wanted(e, wide[spin][k, n]):
                    continue
                for part in c[n]:  # two when spins turn
                    box = np.zeros((*grid, len(up)), complex)
                    box[miller[:, 0], miller[:, 1], miller[:, 2] - low] = part
                    wave = np.fft.ifft2(box @ up, axes=(0, 1)) * scale
                    scope.add(e, x.weight[k], x.k[k], wave, wide[spin][k, n])
        tell(f'k-point {k + 1} of {len(x.k)}')
    return scope


def _corner(x, soft, order):
    """The integral (order 1) and the double integral times two (order 2) of a step at zero that is softened by a Gaussian of this width."""
    x = np.asarray(x, float) / soft
    step, bell = 0.5 * (1 + erf(x / 2**0.5)), np.exp(-0.5 * x**2) / (2 * np.pi) ** 0.5
    return soft * (x * step + bell) if order == 1 else soft**2 * ((x**2 + 1) * step + x * bell)


def cover(x, spread, soft, below=False):
    """A state stands for all k-points nearer to its own than to others. A band that runs evenly spreads it over a range of energies, most in the
    middle and none beyond -spread and spread, which a triangle describes well: the density there at x, or the share below x.
    That nothing lies outside matters: a few A above a surface some states are ten thousand times stronger than others, so the tail of a Gaussian
    would drown the weak ones."""
    order = 2 if below else 1
    parts = [
        s * _corner(np.asarray(x) + shift, soft, order) for s, shift in ((1, spread), (-2, 0), (1, -spread))
    ]
    return np.clip(sum(parts) / (spread**2 * order), 0, 1 if below else None)


def average(electric, density):
    """The potential of an electron in the empty space (eV), from averages over the plane at even steps along the cell: the electric potential (eV) plus
    the exchange and correlation of an even electron gas of the density (1/A^3; Slater, Perdew and Zunger 1981)."""
    BOHR, HARTREE = 0.529177210903, 27.211386245988
    n = np.maximum(np.asarray(density, float) * BOHR**3, 1e-12)
    r = (3 / (4 * np.pi * n)) ** (1 / 3)
    a, b = 1.0529 * r**0.5, 0.3334 * r
    correlation = -0.1423 * (1 + 7 / 6 * a + 4 / 3 * b) / (1 + a + b) ** 2
    return np.asarray(electric, float) + HARTREE * (correlation - (3 * n / np.pi) ** (1 / 3))


class Microscope:
    """levels: (highest filled, lowest empty) state in eV, both the Fermi energy for a metal. voltages: V on the sample; a negative one shows filled
    states. In a crystal with a gap a voltage counts from the edge of the gap. heights: A from the outermost atom on either side, FROM among them.
    ways: symmetries of the slab as (2 x 2 integers R, shift t, turned over?), with x -> R x + t in fractions of the two edges.
    points: of the grid in the plane on which the waves come. potential: of an electron, eV, at even steps along the cell height, see average().

    Plane waves are not made for the faint tails of a state: a few A above a surface what they leave is noise. The waves are therefore used as they are
    up to the height FROM only. Beyond it the potential hardly changes along the surface, so each wave in the plane, exp(i K x), fades by itself:

        u'' = q^2 u,   q^2 = K^2 + (V(z) - E) / KINETIC."""

    def __init__(
        self, cell, low, high, levels, *, voltages, heights, tip, ways, points, potential, step=0.05
    ):
        self.cell, self.levels, self.metal = np.array(cell, float), levels, levels[1] - levels[0] < 1e-6
        self.voltages, self.heights = np.array(voltages, float), np.array(heights, float)
        self.ways = ways or [([[1, 0], [0, 1]], [0, 0], False)]
        self.tip = int(np.abs(self.heights - tip).argmin())
        # Number of heights at which the waves are used as they are
        self.near = int(np.flatnonzero(self.heights < FROM + 1e-6)[-1]) + 1
        near = self.heights[: self.near]
        self.z = np.r_[high + near, low - near]  # where the caller evaluates the waves
        # the potential from the last of these heights outwards, on both sides; the middle of the empty space is the end of it
        height = self.cell[2, 2]
        middle = (height - (high - low)) / 2
        self.path = np.arange(near[-1], self.heights[-1] + STEP / 2, STEP)
        way = np.minimum(self.path, middle)
        z = np.arange(len(potential)) * height / len(potential)
        self.barrier = np.array([np.interp(q, z, potential, period=height) for q in (high + way, low - way)])
        # the waves in the plane that are kept in the picture: a round disc, so that turning the picture leads to no others
        edges = np.linalg.norm(self.cell[:2, :2], axis=1)
        reach = min(np.pi / FINEST, *(2 * np.pi * ((n - 1) // 2) / a for n, a in zip(points, edges)))
        half = np.floor(reach * edges / (2 * np.pi) + 1e-9).astype(int)
        self.shape = tuple(2 * half + 1)
        self.B = 2 * np.pi * np.linalg.inv(self.cell[:2, :2]).T
        G = np.stack(np.meshgrid(*[np.arange(-m, m + 1) for m in half], indexing='ij'), -1).reshape(-1, 2)
        self.G = G[np.linalg.norm(G @ self.B, axis=1) <= reach * (1 + 1e-9)]
        self.waves = np.stack(
            np.meshgrid(*[np.fft.fftfreq(n, 1 / n) for n in points], indexing='ij'), -1
        ).reshape(-1, 2)
        reach = np.abs(self.voltages).max(initial=1.0)
        low, high = levels[0] - reach, levels[1] + reach
        self.energies = np.linspace(low, high, round((high - low) / step) + 1)
        self.sum = np.zeros((len(self.voltages), 2 * len(self.heights), len(self.G)), complex)
        self.map = np.zeros((len(self.energies), 2, len(self.G)), complex)
        self.states = 0
        self.blur = np.zeros(2)  # width of the states within 1 eV of the levels, and how many

    def fade(self, energy, K2, side):
        """u at the heights beyond FROM over u there, for waves with the squares K2 (1/A^2): [wave, height].

        From far away inwards, step by step, with an even potential in each step: there u = a cosh(q z) + b sinh(q z), and p = -u'/u is handed on."""
        square = K2[:, None] + (self.barrier[side] - energy) / KINETIC
        p = np.sqrt(np.maximum(square[:, -1], 0.01))  # beyond the last height nothing changes any more
        q = np.sqrt((square[:, 1:] + square[:, :-1]) / 2 + 0j)
        # Where the energy lies above the potential q is imaginary and the wave does not fade
        q = np.where(np.abs(q) < 1e-6, 1e-6, q)
        c, s = np.cosh(q * STEP).real, (np.sinh(q * STEP) / q).real
        grows = np.ones((len(q), q.shape[1] + 1))  # u over u one step further out
        for i in range(q.shape[1] - 1, -1, -1):
            grows[:, i] = c[:, i] + p * s[:, i]
            p = (p * c[:, i] + (q[:, i] ** 2).real * s[:, i]) / grows[:, i]
        u = np.cumprod(np.concatenate([np.ones((len(q), 1)), 1 / grows[:, :-1]], axis=1), axis=1)
        return u[:, np.rint((self.heights[self.near :] - self.path[0]) / STEP).astype(int)]

    def share(self, energy, spread):
        """How much of a state each voltage reaches."""

        def below(x):
            return cover(x - energy, spread, SOFT, below=True)

        # there are no states in a gap, however far those at its edges are spread
        f = below(self.levels[0]) if self.metal else float(energy < sum(self.levels) / 2)
        v = self.voltages
        return np.where(
            v < 0, np.maximum(f - below(self.levels[0] + v), 0), np.maximum(below(self.levels[1] + v) - f, 0)
        )

    def bell(self, energy, spread):
        """A state spread over the energies of the spectra. What would reach into a gap is folded back at its edge."""
        out = cover(self.energies - energy, spread, WIDTH)
        if not self.metal:
            low, high = self.levels
            filled = energy < (low + high) / 2
            out += cover(2 * (low if filled else high) - self.energies - energy, spread, WIDTH)
            out[self.energies > low + 1e-9 if filled else self.energies < high - 1e-9] = 0
        return out

    def wanted(self, energy, spread):
        reach = spread + 5 * WIDTH
        return self.energies[0] - reach < energy < self.energies[-1] + reach

    def add(self, energy, weight, k, wave, spread=0.01):
        """wave[x, y, height]: one state without its factor exp(i k x), in 1/A^(3/2), on the even grid in the plane at the heights z; the parts of a state
        with two components come one by one. k: fractions of the two reciprocal vectors. weight: electrons in the state when it is full. spread: see spreads()."""
        n = wave.shape[:2]
        K2 = (((self.waves + np.asarray(k)[:2]) @ self.B) ** 2).sum(axis=1)
        use = np.flatnonzero(K2 < 36)  # shorter waves are gone after a fraction of an A
        sides = []
        for side in (0, 1):
            here = wave[:, :, side * self.near : (side + 1) * self.near]
            c = np.fft.fft2(here[:, :, -1]).ravel()
            far = np.zeros((n[0] * n[1], len(self.heights) - self.near), complex)
            far[use] = c[use, None] * self.fade(energy, K2[use], side)
            sides += [here, np.fft.ifft2(far.reshape(*n, -1), axes=(0, 1))]
        density = np.abs(np.concatenate(sides, axis=2)) ** 2
        f = np.fft.fft2(density, axes=(0, 1)) / (n[0] * n[1])
        f = f[self.G[:, 0] % n[0], self.G[:, 1] % n[1]].T * weight
        self.sum += self.share(energy, spread)[:, None, None] * f
        bell = self.bell(energy, spread)
        at = np.flatnonzero(bell > 1e-6)
        self.map[at] += bell[at, None, None] * f[[self.tip, self.tip + len(self.heights)]]
        self.states += 1
        near = weight * (min(abs(energy - x) for x in self.levels) < 1)
        self.blur += np.array([near * spread, near])

    def whole(self, f):
        """The density of all states from that of the irreducible ones. f[..., side, G]"""
        place = {tuple(g): i for i, g in enumerate(self.G.tolist())}
        out = np.zeros_like(f)
        for R, t, turned in self.ways:
            to = np.array([place.get(tuple(g), -1) for g in (self.G @ np.array(R)).tolist()])
            ok = to >= 0
            out[..., to[ok]] += (
                (f[..., ::-1, :] if turned else f) * np.exp(2j * np.pi * self.G @ np.array(t, float))
            )[..., ok]
        return out / len(self.ways)

    def picture(self, f):
        """Fourier components to values on the grid of the picture."""
        out = np.zeros((*f.shape[:-1], *self.shape), complex)
        out[..., self.G[:, 0] % self.shape[0], self.G[:, 1] % self.shape[1]] = f
        return np.fft.ifft2(out, axes=(-2, -1)).real * (self.shape[0] * self.shape[1])

    def save(self, name='stm.npz'):
        nh = len(self.heights)
        current = self.picture(self.whole(self.sum.reshape(len(self.voltages), 2, nh, -1).swapaxes(1, 2)))
        spectra = self.picture(self.whole(self.map))
        sides = 1 if any(turned for *_, turned in self.ways) else 2  # both sides alike: one is enough
        np.savez_compressed(
            name,
            # [voltage, side, height, x, y] in 1/A^3
            current=current[:, :, :sides].swapaxes(1, 2).astype('f4'),
            # [energy, side, x, y] in 1/(eV A^3) at the height of the tip
            spectra=spectra[:, :sides].astype('f4'),
            voltages=self.voltages,
            heights=self.heights,
            energies=self.energies - self.levels[0],
            tip=self.heights[self.tip],
            blur=self.blur[0] / max(self.blur[1], 1e-9),
            cell=self.cell,
        )
