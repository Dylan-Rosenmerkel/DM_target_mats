"""Edges and surfaces from a Wannier model: the states that live at the rim of a crystal, ribbons cut out of a layer, and how many of their bands
carry current.

A Wannier model holds the energies between functions on nearby atoms, H(R). Cutting the crystal means leaving out what lies beyond a plane; the
rest of the model stays. So the atoms at the rim keep the places and the energies they have inside: whether edge states exist and which
bands they join is right, where exactly they lie depends on what the real edge does.

    half a crystal    G(k, E) of the outermost layers, by decimation (Lopez Sancho, Lopez Sancho and Rubio, J. Phys. F 15, 851 (1985)):
                      every step doubles the thickness, so a dozen steps make it endless
    a ribbon          the matrix of N layers side by side, solved directly
    conductance       of an ideal ribbon: e^2/h for every band that crosses the energy moving forward (Landauer)

Along the third axis of the turned cell the crystal is a stack of layers; the first two (for a layer: the first one) run inside the plane of the cut."""

import math
import os
import time

import numpy as np

from . import models
from . import structures as S
from .files import stored

SAME = 1e-2  # eV: functions further apart than some number of layers count as uncoupled if that moves no band by more
LEAN = 1e-5  # eV across a ribbon
WIDE = 4.0  # width of a ribbon over the depth of its edge states: below it the two edges feel each other
CONDUCTANCE = 7.748091729e-5 / 2  # e^2 / h, siemens


# ---------------------------------------------------------------- the model
KEPT = 500_000  # bytes of one stack of matrices


class Model:
    """Functions in a cell and the energies between them. cell [3, 3] (A); at [n, 3]: place of every function, in fractions of the cell;
    H: {(R1, R2, R3): [n, n]}, <function m in the cell at 0 | H | function n in the cell at R>."""

    def __init__(self, cell, at, H):
        self.cell, self.at = np.array(cell, float), np.array(at, float)
        self.n = len(self.at)
        full = {}
        for R, h in H.items():
            full[R] = full.get(R, 0) + np.asarray(h, complex) / 2
            back = tuple(-x for x in R)
            full[back] = full.get(back, 0) + np.asarray(h, complex).conj().T / 2
        self.H = full
        self.R, self.h = np.array(list(full)), np.array(list(full.values()))

    def matrix(self, k):
        """H(k) at the momentum k [3], or at several k [n, 3] (fractions of the reciprocal vectors)."""
        return np.tensordot(np.exp(2j * np.pi * (np.asarray(k, float) @ self.R.T)), self.h, 1)

    def turned(self, M):
        """The same crystal with the lattice vectors M @ cell. M: integers with determinant 1 or -1."""
        M = np.array(M, int)
        back = np.rint(np.linalg.inv(M)).astype(int)
        if abs(round(np.linalg.det(M))) != 1:
            raise ValueError('The new cell must hold as much as the old one.')
        return Model(M @ self.cell, self.at @ back, {tuple(np.array(R) @ back): h for R, h in self.H.items()})

    def moved(self, shift):
        """The same with function i counted in the cell shift[i] away: this decides which ones a cut keeps together."""
        shift = np.array(shift, int)
        H = {}
        for R, h in self.H.items():
            for m, n in zip(*np.nonzero(h)):
                key = tuple(np.array(R) + shift[m] - shift[n])
                if key not in H:
                    H[key] = np.zeros((self.n, self.n), complex)
                H[key][m, n] += h[m, n]
        return Model(self.cell, self.at + shift, H)


def from_wannier(folder, structure):
    """The model of a finished run."""
    from .engines.wannier import TightBinding, read_wout
    from .files import read_text

    h = models.compact(folder)
    if h is not None:
        return Model(h.cell, h.at, h.H)
    tb = TightBinding(folder)
    H = {}

    def add(R, m, n, h):
        if R not in H:
            H[R] = np.zeros((tb.n, tb.n), complex)
        H[R][m, n] += h

    if tb.shifts is None:
        H = {tuple(int(x) for x in R): h for R, h in zip(tb.R, tb.H)}
    else:
        for i, m, n, count, *T in tb.shifts:
            add(tuple(int(x) for x in tb.R[i] + T), m, n, tb.H[i, m, n] / count)
    cell = np.array(structure['cell'], float)
    centres = np.array(read_wout(read_text(os.path.join(folder, 'wannier.wout')))['centres'])
    return Model(cell, centres @ np.linalg.inv(cell), H)


# ---------------------------------------------------------------- cutting
def cell_along(plane, flat=None):
    """Integers M with determinant 1: the first two rows run inside the plane with these Miller indices of the cell, the third one leaves it by one
    layer. For a layer without extent along the axis `flat`, `plane` has a zero there and the first row runs along the edge."""
    h = np.array(plane, int)
    if not h.any():
        raise ValueError('The indices of the plane cannot all be zero.')
    h = h // np.gcd.reduce(h)
    if flat is not None:
        a, b = [i for i in range(3) if i != flat]
        if h[flat]:
            raise ValueError('The edge of a layer must stand upright on it.')
        # x h_a + y h_b = 1 by the extended algorithm of Euclid
        x, y = _bezout(h[a], h[b])
        M = np.zeros((3, 3), int)
        M[0, a], M[0, b] = -h[b], h[a]
        M[1, flat] = 1
        M[2, a], M[2, b] = x, y
        return M
    # rows of the inverse of a unimodular matrix whose first column is h
    g = math.gcd(int(h[0]), int(h[1]))
    if g == 0:
        return np.array([[1, 0, 0], [0, 1, 0], [0, 0, int(h[2])]])
    u, v = _bezout(h[0] // g, h[1] // g)
    p, q = _bezout(g, h[2])
    return np.array([[-h[1] // g, h[0] // g, 0], [-u * h[2], -v * h[2], g], [p * u, p * v, q]])


def _bezout(a, b):
    """x, y with a x + b y = 1 for numbers without a common factor."""
    a, b = int(a), int(b)
    x0, x1, y0, y1 = 1, 0, 0, 1
    r0, r1 = a, b
    while r1:
        k = r0 // r1
        r0, r1 = r1, r0 - k * r1
        x0, x1 = x1, x0 - k * x1
        y0, y1 = y1, y0 - k * y1
    if abs(r0) != 1:
        raise ValueError('These indices have a common factor.')
    return x0 * r0, y0 * r0


def short(cell, M, flat=None):
    """The same plane with short, nearly perpendicular vectors along it, and the third one as upright as it can be."""
    M = M.copy()
    C = lambda i: M[i] @ cell  # noqa: E731
    if flat is None:
        for _ in range(60):  # Gauss reduction of the two vectors in the plane
            if np.dot(C(0), C(0)) > np.dot(C(1), C(1)) + 1e-9:
                M[[0, 1]] = M[[1, 0]] * np.array([[1], [-1]])  # keeps the determinant
            k = int(np.rint(np.dot(C(0), C(1)) / np.dot(C(0), C(0))))
            if k == 0:
                break
            M[1] -= k * M[0]
    A = np.array([C(0), C(1)] if flat is None else [C(0)])
    M[2] -= np.rint(np.linalg.lstsq(A.T, C(2), rcond=None)[0]).astype(int) @ M[: len(A)]
    return M


def planes(z):
    """The gaps between the atomic planes of one layer: [(where to cut, width)], widest first. z [atoms]: height in units of the layer."""
    z = np.sort(np.asarray(z) % 1.0)
    z = z[np.r_[True, np.diff(z) > 1e-3]]
    if len(z) > 1 and z[0] + 1 - z[-1] < 1e-3:
        z = z[:-1]
    gap = np.diff(np.r_[z, z[0] + 1])
    order = np.argsort(-np.round(gap, 3), kind='stable')
    return [(float((z[i] + gap[i] / 2) % 1.0), float(gap[i])) for i in order]


class Cut:
    """A crystal cut along a plane: layers stacked along the third axis, each one coupled to the next only.

    structure: the crystal of the model. plane: Miller indices in its own cell. where: which of the gaps between atomic planes to open,
    0 = the widest."""

    def __init__(self, model, structure, plane, where=0, flat=None):
        M = short(model.cell, cell_along(plane, flat), flat)
        turned = model.turned(M)
        back = np.linalg.inv(turned.cell)
        atoms = np.array([a[1:4] for a in structure['atoms']], float) @ np.array(structure['cell']) @ back
        self.gaps = planes(atoms[:, 2])
        if not 0 <= where < len(self.gaps):
            raise ValueError(f'Different cuts along this plane: {len(self.gaps)}, numbered from 0.')
        cut = self.gaps[where][0]
        # every function stays with its atom; one that sits in a bond goes by its own place
        owner, place = [], []
        for x in turned.at:
            d = atoms - x
            d -= np.rint(d)
            i = int(np.argmin(np.linalg.norm(d @ turned.cell, axis=1)))
            near = np.linalg.norm(d[i] @ turned.cell) < 0.6
            owner.append(i)
            place.append(x + d[i] if near else x)
        place = np.array(place)
        shift = -np.floor(place - np.array([0, 0, cut]) + 1e-6).astype(int)
        self.model = turned.moved(shift)
        self.M, self.cell, self.owner, self.flat = M, turned.cell, np.array(owner), flat
        self.at = place + shift
        self.thickness = abs(np.linalg.det(turned.cell)) / np.linalg.norm(np.cross(*turned.cell[:2]))
        self.reach, self.error = self._range()
        self.n = self.model.n * self.reach

    def _range(self):
        """How many layers apart functions may be to count, and the largest error of a band (eV) from leaving out the others."""
        m, far = self.model, np.abs(self.model.R[:, 2])
        k = np.random.default_rng(0).random((24, 3))
        full, few = np.linalg.eigvalsh(m.matrix(k)), None
        for reach in range(1, int(far.max(initial=1)) + 1):
            use = far <= reach
            phase = np.exp(2j * np.pi * (k @ m.R[use].T))
            few = float(np.abs(np.linalg.eigvalsh(np.tensordot(phase, m.h[use], 1)) - full).max())
            if few < SAME:
                break
        return reach, few

    def layers(self, k, most):
        """Energies between a layer and the one d above it, for d = 0 ... most: [d, n, n], at momentum k [2] along the plane."""
        R, h = self.model.R, self.model.h
        out = np.zeros((most + 1, self.model.n, self.model.n), complex)
        phase = np.exp(2j * np.pi * (R[:, :2] @ np.asarray(k, float)[:2]))
        for d in range(most + 1):
            use = R[:, 2] == d
            if use.any():
                out[d] = np.tensordot(phase[use], h[use], 1)
        return out

    def blocks(self, k):
        """Energies inside a stack of `reach` layers, and between it and the next one, at momentum k [2] along the plane (fractions)."""
        n, N = self.model.n, self.reach
        between = self.layers(k, N)
        inside, across = np.zeros((n * N, n * N), complex), np.zeros((n * N, n * N), complex)
        for i in range(N):
            for j in range(N):
                a = slice(i * n, i * n + n), slice(j * n, j * n + n)
                inside[a] = between[j - i] if j >= i else between[i - j].conj().T
                across[a] = between[N + j - i] if N + j - i <= N else 0
        return inside, across


# ---------------------------------------------------------------- half a crystal
def rim(inside, across, z, steps=40):
    """G of the outermost stack of half a crystal, for all energies z [e] (complex, eV) at once: (at its lower rim, at its upper rim, deep inside),
    each [e, n, n]. inside, across: Cut.blocks(). Each round doubles the thickness that is taken into account. In single precision,
    whose error is far below what a colour shows and whose products take half the time."""
    kind = np.complex64
    inside, across = inside.astype(kind), across.astype(kind)
    full = (z[:, None, None] * np.eye(len(inside))).astype(kind)
    small = 1e-2 * z.imag.min()  # what couplings of this size still change is 1e-4 of the broadening
    low = high = deep = np.broadcast_to(inside, full.shape)
    a = np.broadcast_to(across, full.shape)
    b = np.broadcast_to(across.conj().T, full.shape)
    for _ in range(steps):
        g = np.linalg.inv(full - deep)
        ag, bg = a @ g, b @ g
        up, down = ag @ b, bg @ a
        low, high, deep = low + up, high + down, deep + up + down
        a, b = ag @ a, bg @ b
        if max(np.abs(a).max(), np.abs(b).max()) < small:
            break
    return tuple(np.linalg.inv(full - x) for x in (low, high, deep))


def spectrum(cut, k, E, eta):
    """States per eV on the outermost layer along the momenta k [k, 2]: {'low', 'high', 'inside'}: [k, energy]. inside: a layer far from any rim."""
    n, z = cut.model.n, np.asarray(E) + 1j * eta
    out = {x: np.empty((len(k), len(z))) for x in ('low', 'high', 'inside')}
    blocks = [cut.blocks(q) for q in k]
    # a few energies at a time: matrices that stay in the cache of the processor take a fifth of the time
    step = _stack(len(blocks[0][0])) if blocks else 1

    def one(part):
        i, e = part
        low, high, deep = rim(*blocks[i], z[e])
        for name, G, part in (
            ('low', low, slice(0, n)),
            ('high', high, slice(-n, None)),
            ('inside', deep, slice(0, n)),
        ):
            out[name][i, e] = -np.diagonal(G, axis1=1, axis2=2)[:, part].imag.sum(axis=1) / math.pi

    parts = [(i, slice(s, s + step)) for i in range(len(k)) for s in range(0, len(z), step)]
    models.together(one, parts)
    return out


def _stack(n):
    """How many energies at once for matrices of n orbitals."""
    return max(1, KEPT // (8 * n**2))


def refined(cut, k, x, E, eta, more):
    """spectrum() with `more` further momenta where it changes fastest, so that a steep band is a line and not a row of dots: (k, x, spectrum).
    x: distance along the path, which has no jumps."""
    maps = spectrum(cut, k, E, eta)
    while more > 0:
        change = sum(np.abs(np.diff(maps[a], axis=0)).sum(axis=1) for a in ('low', 'high'))
        # a line that has moved by more than its width changes no more when it moves further: then the widest gap comes first
        worst = np.argsort(-change * np.diff(x))[: min(more, max(8, len(k) // 3))]
        worst = np.sort(worst[np.diff(x)[worst] > 0])
        if not len(worst):
            break
        middle = (k[worst] + k[worst + 1]) / 2
        new = spectrum(cut, middle, E, eta)
        maps = {a: np.insert(m, worst + 1, new[a], axis=0) for a, m in maps.items()}
        k = np.insert(k, worst + 1, middle, axis=0)
        x = np.insert(x, worst + 1, (x[worst] + x[worst + 1]) / 2)
        more -= len(worst)
    return k, x, maps


def depth(cut, k, E):
    """How far (A) a state of energy E inside the gap reaches from a rim into the crystal: over this length its amplitude falls to 1/e. The largest
    value over the momenta k [k, 2]; infinite where the crystal has a state of its own at E."""

    turn = np.exp(
        1j
    )  # no state inside a gap has a factor of size 1, so this one can be left out of the equation

    def one(q):
        inside, across = cut.blocks(q)
        n, unit = len(inside), np.eye(len(inside))
        # states that change by the factor x from one stack to the next: across x^2 + (inside - E) x + across^+ = 0
        left = np.block([[E * unit - inside, -across.conj().T], [unit, 0 * unit]])
        right = np.block([[across, 0 * unit], [0 * unit, unit]])
        y = np.linalg.eigvals(
            np.linalg.solve(left - turn * right, right)
        )  # 1 / (x - turn), zero for an infinite x
        x = np.abs(turn + 1 / np.where(np.abs(y) < 1e-14, 1e-14, y))
        x = x[x < 1 + 1e-6]  # a pair x, 1 / x* for every solution
        x = x.max() if len(x) >= n else 1.0
        return -cut.thickness * cut.reach / math.log(x) if x < 1 - 1e-6 else math.inf

    return max(models.together(one, k), default=0.0)


# ---------------------------------------------------------------- ribbons and slabs
class Ribbon:
    """`layers` layers side by side: a ribbon out of a sheet, or a slab out of a crystal."""

    def __init__(self, cut, layers):
        self.cut, self.layers = cut, int(layers)
        if not 1 <= self.layers <= 200:
            raise ValueError('Between 1 and 200 layers.')
        self.size = cut.model.n * self.layers

    def matrix(self, k):
        n, L = self.cut.model.n, self.layers
        H = np.zeros((n * L, n * L), complex)
        for d, h in enumerate(self.cut.layers(k, min(L - 1, int(self.cut.model.R[:, 2].max())))):
            for i in range(L - d):
                H[i * n : i * n + n, (i + d) * n : (i + d) * n + n] += h if d else h / 2
        return H + H.conj().T

    def bands(self, k, rim=0.0):
        """(energies [k, band], share on the lower rim, share on the upper rim). rim: how deep (A) an edge reaches; 0: a fifth of the width."""
        n, L = self.cut.model.n, self.layers
        z = (self.cut.at[:, 2][None] + np.arange(L)[:, None]).ravel() * self.cut.thickness
        width = np.ptp(z)
        depth = min(rim or width / 5, width / 2)
        low, high = z < z.min() + depth + 1e-6, z > z.max() - depth - 1e-6
        # where two rims are alike their states have equal energy, and any mixture of them is a solution: a slope too small to matter sorts them out
        slope = np.diag(LEAN * (z - z.mean()) / max(width, 1e-9))
        E, A, B = (np.empty((len(k), n * L)) for _ in range(3))

        def one(i):
            E[i], v = np.linalg.eigh(self.matrix(k[i]) + slope)
            w = np.abs(v) ** 2
            A[i], B[i] = w[low].sum(axis=0), w[high].sum(axis=0)

        models.together(one, range(len(k)))
        return E, A, B


def channels(bands, E):
    """How many bands cross each energy E while climbing, over momenta that go once around the zone: bands [k, band], first and last momentum equal.
    In an endless ideal ribbon each of them carries e^2 / h, twice that if it stands for both spins."""
    lo, hi = bands[:-1].ravel(), bands[1:].ravel()
    up = hi > lo
    E = np.asarray(E, float)
    o = np.argsort(E)
    begin = np.searchsorted(E[o], lo[up], side='right')
    end = np.searchsorted(E[o], hi[up], side='right')
    n = np.zeros(len(E) + 1, int)
    np.add.at(n, begin, 1)
    np.add.at(n, end, -1)
    out = np.empty(len(E), int)
    out[o] = np.cumsum(n)[:-1]
    return out


def crossings(bands, low, high, E):
    """How often the states on the lower and on the upper rim cross the energies E [e] between the first and the last momentum: (lower [e], upper [e],
    clear [e]). low, high: share of every state on each rim, from Ribbon.bands(). Not clear: states that belong to neither rim cross as well, so
    the ribbon is too narrow to tell."""
    out = np.zeros((3, len(E)), int)
    lo, hi = np.minimum(bands[:-1], bands[1:]), np.maximum(bands[:-1], bands[1:])
    for i, x in enumerate(E):
        hit = (lo < x) & (hi >= x)
        # of the two ends of a step the one closer to the energy: two bands may change places at the other
        first = np.abs(bands[:-1] - x) < np.abs(bands[1:] - x)
        a, b = np.where(first, low[:-1], low[1:]), np.where(first, high[:-1], high[1:])
        # two states of equal energy on opposite rims may come out as any mixture of both: count what they have together
        A, B, both = a[hit].sum(), b[hit].sum(), (a + b)[hit]
        out[0, i], out[1, i] = np.rint(A), np.rint(B)
        out[2, i] = not hit.any() or (
            both.min() > 0.7 and abs(A - np.rint(A)) < 0.25 and abs(B - np.rint(B)) < 0.25
        )
    return out


def protected(bands, low, high, bottom, top):
    """Whether the states on each rim join the filled bands to the empty ones in a way that no change of the rim can undo: an odd number of
    crossings at every energy of the gap, between two momenta that equal their own negative. For matrices with spin-orbit coupling and without
    magnetic order, and ribbons at least WIDE times as wide as the states of the rim are deep. -> [lower, upper]: True, False, or None where the
    ribbon does not tell."""
    x = crossings(bands, low, high, bottom + (top - bottom) * np.linspace(0.2, 0.8, 7))
    sure = x[2].astype(bool)
    if sure.sum() < 3:
        return [None, None]
    odd = (x[:2, sure] % 2).mean(
        axis=1
    )  # one energy may just meet the point where the two states of a pair touch
    return [True if v > 0.7 else False if v < 0.3 else None for v in odd.tolist()]


def surface(ribbon, bottom, top, points=41):
    """Whether the states on each face of a slab are protected, and whether only as in a weak topological insulator: ([lower, upper] as protected(),
    [lower, upper] True or False). Of the ways from zero momentum to the three others that equal their own negative, a strong topological insulator
    has an odd number with an odd number of crossings, a weak one two."""
    q = np.linspace(0, 1, points)[:, None]
    ways = [
        protected(*ribbon.bands(q * np.array(end)), bottom, top) for end in ((0.5, 0), (0, 0.5), (0.5, 0.5))
    ]
    sides = list(zip(*ways))
    return [True if True in w else None if None in w else False for w in sides], [
        None not in w and sum(w) == 2 for w in sides
    ]


# ---------------------------------------------------------------- one cut of a run
BUDGET = 15.0  # s for the spectrum of one cut; decides how fine it is
LARGEST = 420  # functions in a ribbon or slab
SHADES = 400  # steps of the colour scale of a picture
OWN = 0.6  # share of a state on the rims from which on it counts as living there


def one_way(bands, low, high, bottom, top):
    """How many more channels run forward than backward along the upper rim, over momenta that go once around the zone; along the lower rim it is the
    opposite. The Chern number of the layer, seen at its edge. None where the ribbon does not tell."""
    found = []
    for x in bottom + (top - bottom) * np.linspace(0.2, 0.8, 7):
        up = (bands[:-1] < x) & (bands[1:] >= x)
        down = (bands[:-1] >= x) & (bands[1:] < x)
        first = np.abs(bands[:-1] - x) < np.abs(bands[1:] - x)
        a, b = np.where(first, low[:-1], low[1:]), np.where(first, high[:-1], high[1:])
        n = [s[up].sum() - s[down].sum() for s in (a, b)]
        if abs(n[0] + n[1]) < 0.3 and abs(n[1] - np.rint(n[1])) < 0.3:
            found.append(int(np.rint(n[1])))
    return found[0] if len(found) > 3 and len(set(found)) == 1 else None


def on_rims(low, high):
    """Which states live on the lower and which on the upper rim, from their shares there. Where two rims are alike their states spread over both."""
    both = low + high
    return [(both > OWN) & (s > 0.3 * both) for s in (low, high)]


def indices(at, hkl, flat=None):
    """Miller indices of the conventional cell -> the same plane in the cell of the run, without a common factor."""
    from .plasmons import conventional

    P = conventional(at)  # vectors of the conventional cell over those of the run
    h = np.linalg.solve(P, np.asarray(hkl, float))
    for k in range(1, 13):  # a centred cell makes simple fractions
        if np.abs(h * k - np.rint(h * k)).max() < 1e-4:
            h = np.rint(h * k).astype(int)
            break
    else:
        raise ValueError('This plane does not fit the cell of the run.')
    if flat is not None and h[flat]:
        raise ValueError('The edge of a layer must stand upright on it: its last index is zero.')
    return h // np.gcd.reduce(h)


def usual(at, flat):
    """The cuts people look at first: [(Miller indices, name)]."""
    from .plasmons import conventional, miller

    if flat is None:
        return [(p, '') for p in distinct(at, [(0, 0, 1), (1, 0, 0), (1, 1, 0), (1, 1, 1)])]
    a, b = [i for i in range(3) if i != flat]
    u, v = at.cell[a], at.cell[b]
    P = conventional(at)
    out = []
    for x, y in ((1, 0), (1, 1) if u @ v < -1e-6 else (1, -1) if u @ v > 1e-6 else (1, 1), (0, 1)):
        h = np.zeros(3, int)
        h[a], h[b] = x, y
        out.append((tuple(int(q) for q in miller(P, h)), honeycomb_edge(at, flat, h)))
    return out[:2] if out[0][1] else out


def distinct(at, planes):
    """Miller indices of the conventional cell without those that a symmetry of the crystal turns into an earlier one."""
    if (
        S.spglib is None or 'axes' in at.info
    ):  # a Hamiltonian need not have the symmetry of the atoms that are drawn
        return planes
    turns = S.spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)[
        'rotations'
    ]
    out, seen = [], set()
    for p in planes:
        h = indices(at, p)
        if tuple(h.tolist()) not in seen:
            out.append(p)
            seen |= {tuple((s * h @ R).tolist()) for R in turns for s in (1, -1)}
    return out


def honeycomb_edge(at, flat, h):
    """'zigzag' or 'armchair' for the two simple edges of a hexagonal layer, else ''."""
    if set(at.numbers) == {0}:  # a lattice without atoms may be hexagonal and no honeycomb
        return ''
    cell = at.cell[:]
    a, b = [i for i in range(3) if i != flat]
    u, v = np.linalg.norm(cell[a]), np.linalg.norm(cell[b])
    if abs(u - v) > 0.01 * u or abs(abs(cell[a] @ cell[b]) / (u * v) - 0.5) > 0.01:
        return ''
    along = np.linalg.norm(-h[b] * cell[a] + h[a] * cell[b]) / u
    return 'zigzag' if abs(along - 1) < 0.01 else 'armchair' if abs(along - math.sqrt(3)) < 0.01 else ''


def way(cut, points=121):
    """The momenta of the picture: (k [k, 2], distance, ticks). Along an edge once from one side of the zone to the other; over a surface between
    the symmetric points of its own lattice."""
    if cut.flat is not None:
        q = np.linspace(-0.5, 0.5, points | 1)
        length = 2 * math.pi / np.linalg.norm(cut.cell[0])
        return np.c_[q, 0 * q], (q + 0.5) * length, [[0, '-X'], [0.5 * length, 'G'], [length, 'X']]
    from ase.cell import Cell

    a, b = cut.cell[0], cut.cell[1]
    x = np.linalg.norm(a)
    flat = Cell([[x, 0, 0], [a @ b / x, np.linalg.norm(np.cross(a, b)) / x, 0], [0, 0, 0]])
    path = flat.bandpath(npoints=points, pbc=(1, 1, 0))
    d, at, names = path.get_linear_kpoint_axis()
    return path.kpts[:, :2], d, [[float(p), n] for p, n in zip(at, names)]


def edge_of(model, filled, mesh=None, mirror=True):
    """(top of the filled bands, bottom of the empty ones) of the model on a mesh of momenta. mirror: k and -k have the same energies, as without
    magnetism."""
    axes = np.abs(model.R).max(axis=0) > 0
    n = mesh or (90 if sum(axes) < 3 else 18)
    k = np.array(list(np.ndindex(*[n if a else 1 for a in axes]))) / n
    if mirror:
        k = k[k[:, 0] <= 0.5]
    e = np.concatenate(
        [np.linalg.eigvalsh(model.matrix(q)) for q in np.array_split(k, max(1, len(k) // 100))]
    )
    return float(e[:, filled - 1].max()), float(e[:, filled].min())


def describe_cuts(cut, structure, names):
    """The gaps one can open, in words: which elements face each other and how far apart their planes are."""
    back = np.linalg.inv(cut.cell)
    z = (np.array([a[1:4] for a in structure['atoms']], float) @ np.array(structure['cell']) @ back)[:, 2]
    out = []
    for place, width in cut.gaps:
        above, below = (z - place) % 1.0, (place - z) % 1.0
        facing = [
            ''.join(sorted({n for n, d in zip(names, D) if d < D.min() + 1e-3})) for D in (below, above)
        ]
        out.append({'below': facing[0], 'above': facing[1], 'width': width * cut.thickness})
    return out


class Slow(ValueError):
    """This cut takes longer than the caller wants to wait."""


def compute(job, r, folder, plane, where, patience=math.inf):
    """Everything about one cut of a finished run. Slow, if the spectrum would take more than `patience` seconds: when the layers lie much
    closer together than functions reach, as on the side faces of a layered crystal."""
    at, symbols = models.atoms(job)
    flat = S.vacuum_axis(at)
    about = models.facts(job, folder)
    spin, filled, mirror = not about.double, about.filled, about.reversal
    model = from_wannier(folder, job['structure'])
    h = indices(at, plane, flat)
    cut = Cut(model, job['structure'], h, where, flat)
    if not 0 < filled < model.n:
        raise ValueError(
            'This model holds the filled bands only, so it cannot show what lies inside the gap. Repeat the run with "valence and lowest empty bands".'
        )
    top, bottom = edge_of(model, filled, mirror=mirror)
    gap = bottom - top

    # how fine: from the time one stack takes, the second time, when the libraries are awake
    for _ in range(2):
        inside, across = cut.blocks((0.1, 0.2))
        trial, some = time.perf_counter(), min(8, _stack(len(inside)))
        rim(inside, across, top + np.linspace(-1, 1, some) + 0.01j)
        each = (time.perf_counter() - trial) / some
    room = min(1.5 * about.scale, max(0.6 * about.scale, 2 * gap))
    frozen = (((r.get('wannier') or {}).get('window') or {}).get('froz_max') or math.inf) - top
    affordable = BUDGET * models.threads() / each  # energies times momenta
    momenta = int(np.clip(math.sqrt(affordable), 45, 181))
    E = np.linspace(-room, min(max(gap, 0) + room, frozen), int(np.clip(affordable / momenta, 60, 240)))
    eta = max(1.2 * (E[1] - E[0]), 0.004 * about.scale)
    seconds = each * len(E) * momenta / models.threads()
    if seconds > patience:
        raise Slow(f'This surface takes about {math.ceil(seconds / 60)} min.')
    if flat is None or not mirror:
        k, x, ticks = way(cut, momenta // 2)
        k, x, maps = refined(cut, k, x, E + top, eta, momenta - len(k))
    else:  # an edge answers alike at k and -k
        k, x, ticks = way(cut, momenta)
        k, x = k[: len(k) // 2 + 1], x[: len(x) // 2 + 1]
        k, x, maps = refined(cut, k, x, E + top, eta, momenta - len(k))
        k, x = np.concatenate([k, -k[-2::-1]]), np.concatenate([x, 2 * x[-1] - x[-2::-1]])
        maps = {a: np.concatenate([m, m[-2::-1]]) for a, m in maps.items()}
    z = cut.at[:, 2]
    top_colour = float(np.quantile(np.concatenate([m.ravel() for m in maps.values()]), 0.985))
    out = {
        'plane': [int(v) for v in plane],
        'where': where,
        'layer': flat is not None,
        'name': honeycomb_edge(at, flat, h) if flat is not None else '',
        'usual': [{'plane': list(p), 'name': n} for p, n in usual(at, flat)],
        'cuts': describe_cuts(cut, job['structure'], symbols),
        'rims': [symbols[cut.owner[i]] for i in (np.argmin(z), np.argmax(z))],
        'period': float(np.linalg.norm(cut.cell[0])),
        'thickness': float(cut.thickness),
        'reach': cut.reach,
        'error_meV': 1000 * cut.error,
        'spin': spin,
        'mirror': mirror,
        'paired': about.paired,
        'closed': about.closed,
        'gap': float(gap),
        'eta': float(eta),
        'x': np.round(x, 5).tolist(),
        'ticks': ticks,
        'E': np.round(E, 5).tolist(),
        # n stands for max (n / SHADES)^2 states per eV: the colours follow the square root, and whole numbers make a short file
        'maps': {
            a: np.rint(SHADES * np.sqrt(np.maximum(m, 0) / (top_colour or 1))).astype(int).tolist()
            for a, m in maps.items()
        },
        'max': top_colour,
    }
    if gap > about.closed:
        middle = (top + bottom) / 2
        reach = depth(cut, k[:: max(1, len(k) // 40)], middle)
        out['depth'] = float(reach) if math.isfinite(reach) else None
    if flat is not None:  # the momenta cover the whole zone: their mean is what a tunnelling tip sees
        out['dos'] = {
            a: np.round(np.trapezoid(m, x, axis=0) / (x[-1] - x[0]), 4).tolist() for a, m in maps.items()
        }
    out['strip'] = strip(cut, out, k, filled, top, gap)
    return out


def strip(cut, x, k, filled, top, gap):
    """A ribbon of the layer, or a slab of the crystal: its bands near the gap with the share of each state on the two rims, how many of them carry
    current, which lie inside the gap, and whether they are protected. x: the other results for this cut."""
    most = max(1, LARGEST // cut.model.n)
    wish = max(WIDE * (x.get('depth') or 0), 40 if x['layer'] else 25)
    layers = max(cut.reach, min(math.ceil(wish / cut.thickness), most))
    ribbon = Ribbon(cut, layers)
    out = {'layers': layers, 'width': float(layers * cut.thickness)}
    out['wide'] = bool(x.get('depth') and out['width'] >= WIDE * x['depth'])
    near = filled * layers
    keep = slice(max(0, near - 30), near + 30)
    insulator = gap > x['closed']
    if x['layer']:
        some = np.linspace(-0.5, 0.0, 81) if x['mirror'] else np.linspace(-0.5, 0.5, 161)
        e, low, high = ribbon.bands(np.c_[some, 0 * some])
        if not x['mirror']:
            if insulator and out['wide']:
                out['one_way'] = one_way(e, low, high, top, top + gap)
        elif insulator and x['spin'] and out['wide']:
            out['protected'] = protected(e, low, high, top, top + gap)
        if x['mirror']:
            e, low, high = (np.concatenate([a, a[-2::-1]]) for a in (e, low, high))
        d = np.linspace(0, x['x'][-1], len(e))
        E = np.linspace(x['E'][0], x['E'][-1], 400)
        n = channels(e, E + top) * (1 if x['spin'] else 2)
        out['channels'] = {'E': np.round(E, 5).tolist(), 'n': n.tolist()}
        if insulator:
            # at one energy two bands may just meet, and count as none: the middle one of three energies
            around = channels(e, top + gap * np.array([0.47, 0.5, 0.53]))
            out['carries'] = int(np.median(around)) * (1 if x['spin'] else 2)
    else:
        # evenly along the path, and closer where the picture has more momenta
        way_ = np.linspace(0, 1, len(k)) + np.array(x['x']) / x['x'][-1]
        some = np.unique(np.abs(way_[:, None] - np.linspace(0, 2, 81)).argmin(axis=0))
        e, low, high = ribbon.bands(k[some])
        d = np.array(x['x'])[some]
        if insulator and x['spin'] and x['mirror'] and out['wide']:
            out['protected'], out['weak'] = surface(ribbon, top, top + gap)
    if insulator:
        free = (e > top + 0.05 * gap) & (e < top + 0.95 * gap)
        # an odd number of crossings leaves no energy of the gap out, also where the momenta of this picture miss a steep band
        through = [v is True for v in out.get('protected', (False, False))]
        if out.get('one_way'):
            through = [True, True]
        out['in_gap'] = [
            [0.0, gap]
            if all_
            else [float(e[m].min() - top), float(e[m].max() - top)]
            if (m := free & s).any()
            else None
            for s, all_ in zip(on_rims(low, high), through)
        ]
    out.update(
        x=np.round(d, 5).tolist(),
        e=np.round(e[:, keep] - top, 5).tolist(),
        low=np.round(low[:, keep], 2).tolist(),
        high=np.round(high[:, keep], 2).tolist(),
    )
    return out


VERSION = 9


def view(job, r, folder, q, patience=math.inf):
    """One cut of a run; the answer is kept in its folder. q: {plane: Miller indices, where: which gap between the planes to open}."""
    if not models.exists(folder):
        raise ValueError('This run has no model yet.')
    at = S.from_dict(job['structure'])
    plane = [int(x) for x in q.get('plane') or usual(at, S.vacuum_axis(at))[0][0]]
    where = int(q.get('where') or 0)
    name = 'edge_' + '_'.join(map(str, plane)) + f'_{where}.json'
    version = [VERSION, models.stamp(folder)]
    return stored(folder, name, version, lambda: compute(job, r, folder, plane, where, patience))


LARGE = ('x', 'E', 'maps', 'dos', 'strip', 'usual', 'cuts')


def first(job, r, folder):
    """The usual cuts in short, for the results of a run: [view() without its curves]. Later ones that take long wait until somebody asks for them."""
    at = S.from_dict(job['structure'])
    out = []
    for plane, _ in usual(at, S.vacuum_axis(at))[:2]:
        try:
            v = view(job, r, folder, {'plane': list(plane)}, math.inf if not out else 60)
        except Slow:
            continue
        out.append(
            {k: a for k, a in v.items() if k not in LARGE}
            | {k: a for k, a in v['strip'].items() if k not in ('x', 'e', 'low', 'high', 'channels')}
        )
    return out


# ---------------------------------------------------------------- the page of a run
def _place(x, side=None):
    """'the zigzag edge', 'the (001) surface', and with a side what it ends in."""
    name = (
        x['name'] + ' edge'
        if x['name']
        else f'({_miller(x["plane"])}) ' + ('edge' if x['layer'] else 'surface')
    )
    return f'the {name}' if side is None else f'the {name} that ends in {x["rims"][side]}'


def _miller(plane):
    return ''.join(f'{v}' if v >= 0 else f'{-v}\u0305' for v in plane)


def _range(v):
    return f'{v[0]:.2f} to {v[1]:.2f} eV'


WEAK = (
    'They cross the gap an odd number of times on two of three ways through the momenta: a weak topological insulator. A regular surface keeps them, '
    'one whose atoms pair up in a longer pattern can lose them'
)


def sections(job, r, folder, extra):
    from .analysis import item

    if job['goal'] not in ('edges', 'hamiltonian') or not r.get('edges'):
        return []
    L = r['edges']
    extra['edges'] = {'cut': view(job, r, folder, {'plane': L[0]['plane'], 'where': L[0]['where']})}
    noun = 'edge' if L[0]['layer'] else 'surface'
    I = []
    for x in L:
        same = x['rims'][0] == x['rims'][1]
        if 'in_gap' in x:
            for side in (0,) if same else (0, 1):
                v = x['in_gap'][side]
                I.append(
                    item(
                        f'States on {_place(x, None if same else side)}',
                        'none in the gap'
                        if not v
                        else 'all through the gap'
                        if v[1] - v[0] > 0.85 * x['gap']
                        else _range(v),
                        '',
                        f'Above the highest filled state inside; the gap is {x["gap"]:.2f} eV'
                        if v
                        else f'Nothing inside the gap of {x["gap"]:.2f} eV belongs to this {noun}',
                    )
                )
        if x.get('protected'):
            p, weak = x['protected'], any(x.get('weak') or [])
            I.append(
                item(
                    f'Protected on {_place(x)}',
                    'on a clean surface'
                    if weak
                    else 'yes'
                    if True in p
                    else 'not decided'
                    if None in p
                    else 'no',
                    '',
                    WEAK
                    if weak
                    else 'They cross the gap an odd number of times: dirt and roughness cannot remove them as long as nothing magnetic is there'
                    if True in p
                    else 'The ribbon is too narrow to tell its two rims apart'
                    if None in p
                    else 'They cross the gap an even number of times, so the right atoms on the rim can remove them',
                )
            )
        if x.get('one_way') is not None:
            n = x['one_way']
            I.append(
                item(
                    f'Channels in one direction on {_place(x)}',
                    abs(n),
                    '',
                    'No scattering can turn them back: there is no way back on this edge. On the opposite edge they run the other way'
                    if n
                    else 'As many run forward as backward, so roughness can stop them',
                )
            )
        if x.get('carries') is not None and not x.get('paired'):
            I.append(
                item(
                    f'A ribbon along {_place(x)} carries',
                    f'{x["carries"]} e²/h' if x['carries'] else 'nothing',
                    '',
                    'In the middle of the gap, both edges together, without any scattering'
                    if x['carries']
                    else 'In the middle of the gap',
                )
            )
        if x.get('depth'):
            I.append(
                item(
                    f'Reach from {_place(x)} inwards',
                    x['depth'],
                    'A',
                    'In the middle of the gap the amplitude falls to 1/e over this distance',
                )
            )
    if not any('in_gap' in x for x in L):
        I = [
            item(
                'Gap of the ' + ('layer' if L[0]['layer'] else 'crystal'),
                'none',
                '',
                f'States of the {noun} lie on top of those inside. The pictures show where the {noun} has more than the inside',
            )
        ]
    return [
        {
            'id': 'edges',
            'title': 'Where the layer ends' if L[0]['layer'] else 'Where the crystal ends',
            'items': I,
        }
    ]


def headline(r):
    """The answer in a few words, for lists."""
    L = r.get('edges') or []
    if not L:
        return None
    if any(True in (x.get('protected') or []) for x in L):
        if any(True in (x.get('weak') or []) for x in L):
            return 'surface states of a weak topological insulator'
        return 'protected edge states' if L[0]['layer'] else 'protected surface states'
    found = [x for x in L if any(x.get('in_gap') or [])]
    noun = 'edge' if L[0]['layer'] else 'surface'
    if found:
        x = found[0]
        return f'{x["name"] or "(" + _miller(x["plane"]) + ")"} {noun}: states in the gap'
    return (
        f'no {noun} states in the gap'
        if any('in_gap' in x for x in L)
        else f'no gap; {noun} states overlap with it'
    )


def trust(job, r, extra, add):
    if job['goal'] not in ('edges', 'hamiltonian') or not r.get('edges'):
        return
    x = r['edges'][0]
    if job['goal'] == 'hamiltonian':
        if x['error_meV'] > 1000 * SAME:
            add('warn', 'Far couplings left out', f'They move the bands by up to {x["error_meV"]:.0f} meV.')
        return
    add(
        'info',
        'The rim keeps the places of the inside',
        f'The atoms next to the {"edge" if x["layer"] else "surface"} stay where they are inside, and nothing is attached to their open bonds. Real ones move and bind hydrogen or oxygen, which shifts '
        'the energies of ordinary states by tenths of an eV or removes them. Protected states only change their shape.',
    )
    if x['error_meV'] > 1000 * SAME:
        add('warn', 'Far couplings left out', f'They move the bands by up to {x["error_meV"]:.0f} meV.')
    if not x.get('spin') and not (r.get('gap') or {}).get('metal'):
        add(
            'info',
            'Protection needs spin-orbit coupling',
            'This run left it out, so it cannot tell whether states are protected. For heavy elements repeat it with Quantum ESPRESSO and spin-orbit coupling.',
        )
    if job['params'].get('spin'):
        add('warn', 'Magnetic order', 'Protection as in a topological insulator does not hold in a magnet.')


def tables(row, T, extra):
    x = (extra.get('edges') or {}).get('cut')
    if not x:
        return
    s = x['strip']
    n = len(s['e'][0])
    head = [f'{a}{i + 1}' for i in range(n) for a in ('band', 'low', 'high')]
    T['ribbon_bands' if x['layer'] else 'slab_bands'] = '\n'.join(
        [row('distance_per_A', *head)]
        + [row(a, *[v for b in zip(*c) for v in b]) for a, *c in zip(s['x'], s['e'], s['low'], s['high'])]
    )
    if s.get('channels'):
        T['ribbon_conductance'] = '\n'.join(
            ['energy_eV,conductance_e2_per_h']
            + [row(a, b) for a, b in zip(s['channels']['E'], s['channels']['n'])]
        )
    if x.get('dos'):
        T['edge_states'] = '\n'.join(
            ['energy_eV,lower_edge_per_eV,upper_edge_per_eV,inside_per_eV']
            + [row(*v) for v in zip(x['E'], x['dos']['low'], x['dos']['high'], x['dos']['inside'])]
        )
