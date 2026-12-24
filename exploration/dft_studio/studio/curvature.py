"""Berry curvature and spin of the bands, from a Wannier model.

The state of an electron changes as its momentum does. If it comes back turned after a small loop, the band has a Berry curvature there,

    W_n(k) = curl A_n(k),   A_n = i <u_n | d/dk u_n>,

and in an electric field E the electron drifts sideways with the velocity (e / hbar) E x W: the Hall effect without a magnetic field. Time reversal
makes the curvature at -k the opposite of that at k, inversion makes them equal; a crystal with both has none.

A model holds the energies H(T) between functions in cells a lattice vector T apart, their positions r(T) and, with spin-orbit coupling, their spins S(T).
Wang, Yates, Souza and Vanderbilt, Phys. Rev. B 74, 195118 (2006): with U the states of H(k) = sum_T exp(ikT) H(T), a bar for U^+ ... U, and
D_nm = (dH/dk)_nm / (E_m - E_n),

    W_ab = bar(dA_b/dk_a - dA_a/dk_b) - [D_a, bar(A_b)] + [D_b, bar(A_a)] - i [D_a, D_b].

Added over all filled bands, only pairs of a filled and an empty band count, so touching filled bands do no harm.

A current of spin across the field comes from the same sum with the velocity along the current replaced by {spin, velocity} / 2 (the spin Hall effect):
Ryoo, Park and Souza, Phys. Rev. B 99, 235113 (2019), here between the bands of the model."""

import math
import os

import numpy as np

SAME = 1e-5  # eV: states closer than this count as one level
LEVEL = 1e-3  # eV: bands closer than this are shown as one, with their mean curvature and spin
CHUNK = 256  # momenta at once
HBAR = 6.582119569e-16  # eV s
CONDUCTANCE = 2.434134e-4  # e^2 / hbar, siemens
PAIRS = ((1, 2), (2, 0), (0, 1))  # the two directions whose curl points along x, y, z


class Bloch:
    """The states of a Wannier model at any momentum.

    cell [3, 3] (A); T [m, 3]: lattice vectors, integers; H [m, n, n] (eV); r [m, 3, n, n] (A); S [m, 3, n, n]: spin, in units of hbar / 2, or None."""

    def __init__(self, cell, T, H, r, S=None):
        self.cell, self.T = np.array(cell, float), np.array(T, int)
        self.n = H.shape[-1]
        X = self.T @ self.cell
        self.H = np.asarray(H, complex).reshape(len(X), -1)
        self.dH = self._flat(1j * X[:, :, None, None] * np.asarray(H)[:, None])
        r = np.asarray(r)
        self.r = self._flat(r)
        self.curl = self._flat(
            1j
            * np.stack([X[:, a, None, None] * r[:, b] - X[:, b, None, None] * r[:, a] for a, b in PAIRS], 1)
        )
        self.S = None if S is None else self._flat(np.asarray(S))

    @staticmethod
    def _flat(x):
        return x.reshape(len(x), -1).astype(np.complex64)

    def _sum(self, phase, x):
        return (phase @ x).reshape(len(phase), -1, self.n, self.n)

    def energies(self, k):
        """[k, band] (eV) at momenta in fractions of the reciprocal vectors."""
        out = []
        for q in self._parts(k):
            h = self._sum(np.exp(2j * np.pi * (q @ self.T.T)), self.H)[:, 0]
            out.append(np.linalg.eigvalsh((h + h.conj().swapaxes(1, 2)) / 2))
        return np.concatenate(out)

    @staticmethod
    def _parts(k):
        k = np.atleast_2d(np.asarray(k, float))
        return [k[i : i + CHUNK] for i in range(0, len(k), CHUNK)]

    def states(self, k, filled=None, more=()):
        """What the bands do at the momenta k: a dictionary of arrays

        e [k, band] (eV), v [k, band, 3]: slope (eV A), W [k, band, 3]: curvature (A^2), s [k, band, 3]: spin, from -1 to 1 (None without
        spin-orbit coupling), and with a number of filled bands, or a Fermi energy as a float, sea [k, 3]: curvature of all filled states together.

        more: 'current' adds J [k, band, 3, 3] (A^2), the same as W for a current along a of spin c with the field along b, J[..., c, ab];
        'light' adds the chance p [k, empty, filled, 2] that light turning counter-clockwise or clockwise in the x-y plane lifts an electron."""
        parts = [self._states(q, filled, more) for q in self._parts(k)]
        return {x: None if parts[0][x] is None else np.concatenate([p[x] for p in parts]) for x in parts[0]}

    def _states(self, k, filled, more=()):
        phase = np.exp(2j * np.pi * (k @ self.T.T))
        h = self._sum(phase, self.H)[:, 0]
        e, U = np.linalg.eigh((h + h.conj().swapaxes(1, 2)) / 2)
        phase, u = phase.astype(np.complex64), U.astype(np.complex64)[:, None]

        def bar(x):
            x = self._sum(phase, x)
            x = (x + x.conj().swapaxes(2, 3)) / 2
            return u.conj().swapaxes(2, 3) @ x @ u

        dH, A, W = bar(self.dH), bar(self.r), bar(self.curl)
        gap = e[:, None, :] - e[:, :, None]  # E_m - E_n at [n, m]
        apart = np.abs(gap) > SAME
        D = dH * np.where(apart, 1 / np.where(apart, gap, 1), 0)[:, None]
        diagonal = lambda x: np.diagonal(x, axis1=2, axis2=3).real  # noqa: E731
        out = {
            'e': e,
            'v': diagonal(dH).swapaxes(1, 2),
            'W': self._loop(D, A, W).swapaxes(1, 2),
            's': None if self.S is None else diagonal(bar(self.S)).swapaxes(1, 2),
            'sea': None,
        }
        if more:
            v = dH - 1j * gap[:, None] * A  # the whole velocity, i [H, r]
        if 'current' in more:
            S, over = bar(self.S), np.where(apart, 1 / np.where(apart, gap, 1) ** 2, 0)
            J = np.empty((*e.shape, 3, 3), np.float32)
            for c in range(3):
                for i, (a, b) in enumerate(PAIRS):
                    j = (S[:, c] @ v[:, a] + v[:, a] @ S[:, c]) / 2
                    J[:, :, c, i] = -2 * np.einsum('knm,kmn,knm->kn', j, v[:, b], over).imag
            out['J'] = J
        if 'light' in more:
            up, low = slice(filled, None), slice(0, filled)
            out['p'] = np.stack([np.abs(v[:, 0, up, low] + x * v[:, 1, up, low]) ** 2 for x in (1j, -1j)], -1)
        if filled is not None:
            f = e < filled if isinstance(filled, float) else np.arange(self.n) < filled
            f = np.broadcast_to(f, e.shape)
            across = f[:, None, :] != f[:, :, None]
            out['sea'] = (self._loop(D * across[:, None], A * across[:, None], W) * f[:, None]).sum(2)
        return out

    @staticmethod
    def _loop(D, A, W):
        """The diagonal of W - [D_a, A_b] + [D_b, A_a] - i [D_a, D_b] for the three pairs of directions."""

        def swap(x, y):
            return np.einsum('knm,kmn->kn', x, y) - np.einsum('knm,kmn->kn', y, x)

        return np.stack(
            [
                np.diagonal(W[:, c], axis1=1, axis2=2)
                - swap(D[:, a], A[:, b])
                + swap(D[:, b], A[:, a])
                - 1j * swap(D[:, a], D[:, b])
                for c, (a, b) in enumerate(PAIRS)
            ],
            1,
        ).real


# ---------------------------------------------------------------- the model of a run
def read_positions(path):
    """R [m, 3], how many equal vectors share each, r [m, 3, n, n] (A) from wannier_tb.dat."""
    with open(path) as f:
        for _ in range(4):
            f.readline()
        n, m = int(f.readline()), int(f.readline())
        shared = []
        while len(shared) < m:
            shared += [int(x) for x in f.readline().split()]
        text = f.read().split('\n')
    lines = [x for x in text if x.strip()]
    lines = lines[m * (n * n + 1) :]  # the energies come first
    R, rows = [], []
    for i in range(m):
        block = lines[i * (n * n + 1) : (i + 1) * (n * n + 1)]
        R.append([int(x) for x in block[0].split()])
        rows += block[1:]
    x = np.array(' '.join(rows).split(), float).reshape(m, n, n, 8)[..., 2:]
    # the first function runs fastest in the file
    return np.array(R), np.array(shared), (x[..., ::2] + 1j * x[..., 1::2]).transpose(0, 3, 2, 1)


def from_run(folder, structure):
    """The Bloch model of a finished Wannier run and whether its positions are complete (older runs kept the centres of the functions alone)."""
    from .engines.wannier import SEED, TightBinding, read_wout
    from .files import read_text

    tb = TightBinding(folder)
    n, index = tb.n, {tuple(R): i for i, R in enumerate(tb.R)}
    path = os.path.join(folder, SEED + '_tb.dat')
    whole = os.path.exists(path)
    r = np.zeros((len(tb.R), 3, n, n), complex)
    if whole:
        R, shared, x = read_positions(path)
        r[[index[tuple(q)] for q in R]] = x / shared[:, None, None, None]
    else:
        centres = np.array(read_wout(read_text(os.path.join(folder, SEED + '.wout')))['centres'])
        r[index[0, 0, 0]][:, range(n), range(n)] = centres.T
    fields = [tb.H[:, None], r]
    spin = os.path.join(folder, 'spin.npz')
    if os.path.exists(spin):
        with np.load(spin) as f:
            fields.append(between(f['k'], f['S'], tb.R, shared_of(folder)))
    X = np.concatenate(fields, 1)
    if tb.shifts is None:
        T, X = tb.R, X
    else:
        s = tb.shifts
        T, place = np.unique(tb.R[s[:, 0]] + s[:, 4:], axis=0, return_inverse=True)
        Y = np.zeros((len(T), *X.shape[1:]), complex)
        np.add.at(
            Y,
            (place.ravel(), slice(None), s[:, 1], s[:, 2]),
            X[s[:, 0], :, s[:, 1], s[:, 2]] / s[:, 3, None],
        )
        X = Y
    return Bloch(structure['cell'], T, X[:, 0], X[:, 1:4], X[:, 4:7] if X.shape[1] > 4 else None), whole


def shared_of(folder):
    """How many equally far copies each lattice vector of wannier_hr.dat has."""
    from .engines.wannier import SEED

    with open(os.path.join(folder, SEED + '_hr.dat')) as f:
        f.readline()
        f.readline()
        m, out = int(f.readline()), []
        while len(out) < m:
            out += [int(x) for x in f.readline().split()]
    return np.array(out)


def between(k, S, R, shared):
    """S [k, 3, n, n] on the grid of the run -> S(R) between functions R cells apart, as wannier90 defines H(R)."""
    phase = np.exp(-2j * np.pi * (R @ np.asarray(k).T)) / len(k)
    return np.tensordot(phase, S, 1) / shared[:, None, None, None]


# ---------------------------------------------------------------- numbers
def levels(e, x):
    """x [k, band, ...] with bands of the same energy e [k, band] replaced by their mean: alone neither has a curvature or a spin of its own."""
    out = np.array(x)
    group = np.concatenate([np.zeros((len(e), 1), int), np.cumsum(np.diff(e, axis=1) > LEVEL, axis=1)], 1)
    for g in range(group.max() + 1):
        m = group == g
        n = m.sum(1)
        mean = np.where(m[..., None], x.reshape(*e.shape, -1), 0).sum(1) / np.maximum(n, 1)[:, None]
        out.reshape(*e.shape, -1)[m] = np.repeat(mean, n, axis=0)
    return out


def even(grid):
    """Momenta in the middle of the cells of a grid, in fractions."""
    return np.stack(np.meshgrid(*[(np.arange(g) + 0.5) / g for g in grid], indexing='ij'), -1).reshape(-1, 3)


def chern(model, filled, n=60, flat=2):
    """The curvature of the filled bands of a layer added over the zone, over 2 pi: a whole number for an insulator (its Hall conductance in e^2 / h)."""
    a, b = (i for i in range(3) if i != flat)
    grid = [1 if i == flat else n for i in range(3)]
    k = even(grid) * [i != flat for i in range(3)]
    B = 2 * np.pi * np.linalg.inv(model.cell).T
    return float(model.states(k, filled)['sea'].mean(0) @ np.cross(B[a], B[b]) / (2 * np.pi))


def fermi_level(model, filled, grid):
    """The energy (eV) below which the bands hold `filled` electrons, from an even grid."""
    e = np.sort(model.energies(even(grid)), axis=None)
    n = int(round(filled * len(e) / model.n))
    return float((e[n - 1] + e[n]) / 2)


def hall(model, fermi, grid, spin=False):
    """Hall conductivity at the Fermi energies [m] (eV) from an even grid of momenta, and its uncertainty: half the difference of the two interleaved
    halves of the grid.

    -> two arrays [m, 3] (S/cm): the anomalous part for (yz, zx, xy), current along the first axis and field along the second. spin: [m, 3, 3] in
    (hbar / e) S/cm, the current of the spin along x, y, z instead of charge."""
    fermi = np.atleast_1d(np.asarray(fermi, float))
    name, more = ('J', ('current',)) if spin else ('W', ())
    half = (np.indices(grid).sum(0) % 2).ravel()
    sums, start = [0, 0], 0
    for q in model._parts(even(grid)):
        x = model.states(q, more=more)
        filled = (x['e'][:, None] < fermi[:, None]).astype(float)
        for i in (0, 1):
            m = half[start : start + len(q)] == i
            sums[i] = sums[i] + np.einsum('kmn,kn...->m...', filled[m], x[name][m], optimize=True)
        start += len(q)
    scale = -CONDUCTANCE * 1e8 / abs(np.linalg.det(model.cell)) / (2 if spin else 1)
    halves = [scale * s / max(1, (half == i).sum()) for i, s in enumerate(sums)]
    return scale * (sums[0] + sums[1]) / len(half), np.abs(halves[0] - halves[1]) / 2


def drift(curvature, field=1e6):
    """Sideways speed (m/s) of an electron with this curvature (A^2) in a field across it (V/m)."""
    return field * 1e-10 * abs(curvature) / HBAR * 1e-10


def rashba(energy, distance):
    """The strength (eV A) of a splitting linear in the momentum, from how far the band edge moved away from a point that time reversal maps to
    itself (1/A) and what it gained there (eV): E = a k^2 - alpha k has its minimum -alpha k0 / 2 at k0."""
    return 2 * energy / distance if distance > 0 else math.nan
