"""The start of a cycle from what earlier arrangements of the same atoms have taught.

What a crystal changes about the density of its free atoms is a smooth function of the places of the nuclei. A Gaussian process passes through the
arrangements that are known and says what lies between and beyond them, as a sum of the known ones with weights that add up to 1. The projector on the
filled states is a smooth function as well, and is a sum of the same kind. How far the process may look, and how much noise the known results have, it
finds out by itself: of a few settings it takes the one that would have predicted the last arrangements best.

How the electrons answer to a change of the density hardly depends on where the atoms are either. What the mixing has learned about it in one
arrangement it can use in the next. When atoms move in small steps, one solution of the electrons in the predicted potential is then enough."""

import math

import numpy as np

from .crystal import BOHR, HARTREE
from .scf import FULL, START, carried, states_from, taken_over
from .team import ALONE

ROOM = 8  # arrangements that are remembered
MEMORY = 1.5e9  # bytes: the most that their states may take
# (bohr: distance over which a density changes much; noise of the known results, as a share of the variance)
SETTINGS = [(length, noise) for length in (0.5, 1.0, 2.0, 4.0) for noise in (1e-3, 1e-5, 1e-7, 1e-9, 1e-11)]
USUAL = (1.0, 1e-7)  # until there is enough to choose from
TESTS = 3  # the last arrangements, which a setting must predict from those before them
# How fast a gap can change (Hartree per bohr that atoms move, Hartree per unit strain). The largest found by moving all atoms of Si, C, BN, MgO, LiF,
# GaN, PbS, H2O and C2H4 at random: 36 eV/Angstrom, in diamond.
STEEP, STRAINED = 50 * BOHR / HARTREE, 100 / HARTREE
LEAST = 1e-6  # a smaller weight is left out of the states


def weights(D, now, known, setting):
    """The weights of the arrangements `known` in that of `now`. D: squares of the distances between all of them."""
    length, noise = setting
    n = len(known)
    M = np.ones((n + 1, n + 1))
    M[:n, :n] = np.exp(-D[np.ix_(known, known)] / (2 * length**2)) + noise * np.eye(n)
    M[n, n] = 0
    side = np.append(np.exp(-D[now, known] / (2 * length**2)), 1)
    return np.linalg.lstsq(M, side, rcond=1e-15)[0][:n]


def lessons(D, G):
    """(the setting that would have predicted the last arrangements best, the square of the largest miss it would have made). G: products of the known
    results with each other."""
    n = len(G)
    if n < 3:
        return USUAL, max(G[0, 0] + G[-1, -1] - 2 * G[0, -1], 0.0)
    known = [list(range(i)) for i in range(max(2, n - TESTS), n)]

    def misses(setting):
        w = [np.append(weights(D, len(x), x, setting), -1) for x in known]
        return [max(x @ G[: len(x), : len(x)] @ x, 1e-14 * G[len(x) - 1, len(x) - 1]) for x in w]

    found = [misses(s) for s in SETTINGS]
    chosen = min(range(len(SETTINGS)), key=lambda i: sum(map(math.log, found[i])))
    return SETTINGS[chosen], max(found[chosen])


class History:
    """The last ground states of atoms that move, or of a cell that changes, little by little."""

    def __init__(self, room=ROOM):
        self.room, self.kind = room, None
        self.forget()

    def forget(self):
        self.past, self.pairs = [], []
        # products of the known results with each other
        self.densities, self.projectors = np.zeros((0, 0)), np.zeros((0, 0))

    def __len__(self):
        return len(self.past)

    @property
    def last(self):
        return self.past[-1] if self.past else None

    def keep(self, r):
        """Adds a result of scf.ground_state."""
        c = r['crystal']
        if self.kind != _kind(c, r['k']):
            self.forget()
        self.kind = _kind(c, r['k'])
        rho, held = r['next']
        one = {name: r[name] for name in START}
        one |= {'density': rho[0], 'kinetic': rho[1] if len(rho) == 2 else None, 'shells': held}
        one['change'] = rho[0] - c.from_atoms('density')
        one['starts'] = [x.astype(np.complex64 if np.iscomplexobj(x) else np.float32) for x in r['starts']]
        self.past.append(one)
        self.densities = _grown(self.densities, self._densities(c))
        self.projectors = _grown(self.projectors, self._projectors(c, r['points']))
        self.pairs = r['pairs']
        most = max(1, MEMORY // sum(x.nbytes for x in one['starts']))
        while len(self.past) > min(self.room, most):
            del self.past[0]
            self.densities, self.projectors = self.densities[1:, 1:], self.projectors[1:, 1:]

    def _densities(self, c):
        """The electrostatic energy between the changes of the last density and of all others, all of them put into the crystal c."""
        weight = 2 * np.pi * c.volume * np.where(c.g2 > 1e-10, 1 / np.maximum(c.g2, 1e-10), 0)
        changes = [taken_over(c, b['crystal'], b['change']) for b in self.past]
        return np.array([np.vdot(x * weight, changes[-1]).real for x in changes])

    def _projectors(self, c, points):
        """The products of the projector on the last filled states with those on all others, at two of the momenta."""
        filled, out = _filled(c), np.zeros(len(self.past))
        for j in range(0, len(points), max(1, len(points) // 2))[:2]:
            many = [
                states_from(c, points[j], b['crystal'], b['waves'][j], b['starts'][j])[:, :filled]
                for b in self.past
            ]
            out += [np.linalg.norm(x.conj().T @ many[-1]) ** 2 for x in many]
        return out

    def _distances(self, crystal):
        """Squares of the distances between all arrangements, the new one last (bohr^2). An atom may be taken at any of its images. When the cell
        changes, that counts like the way of an atom at its corner."""
        known = [(b['crystal'].cell, b['crystal'].places - b['crystal'].moved) for b in self.past]
        known.append((crystal.cell, crystal.places - crystal.moved))
        out = np.zeros((len(known),) * 2)
        for i, (cell, x) in enumerate(known):
            for j, (other, y) in enumerate(known[:i]):
                way = (x - y - np.rint(x - y)) @ (cell + other) / 2
                out[i, j] = out[j, i] = (way**2).sum() + ((cell - other) ** 2).sum()
        return out

    def pairs_for(self, crystal):
        """What the mixing has learned (Mixer.pairs), for the plane waves of this crystal and with its symmetry, which the potential must keep."""
        if not self.past:
            return []
        c, last = crystal, self.last['crystal']
        size, rows = len(last.m), 1 if self.last['kinetic'] is None else 2

        def fitted(x):
            parts = [c.symmetrise(taken_over(c, last, x[i * size : (i + 1) * size])) for i in range(rows)]
            if c.shells:
                held = c.shells.carried(x[rows * size :].real, last)
                parts.append(c.shells.symmetrised(c.shells.split(held)))
            return np.concatenate(parts)

        return [(fitted(a), fitted(b)) for a, b in self.pairs]

    def start(self, crystal, points, each=ALONE):
        """(density, density of the kinetic energy or None, occupations of the shells, states at every momentum, the error to expect of that density
        in Hartree or None) for a new arrangement."""
        c, n = crystal, len(self.past)
        if n == 1 or self.kind != _kind(c, [p.k for p in points]):
            return *carried(c, points, self.last), None
        D, new, known = self._distances(c), n, list(range(n))
        setting, miss = lessons(D[:n, :n], self.densities)
        w = weights(D, new, known, setting)

        def mixed(name):
            return sum(x * taken_over(c, b['crystal'], b[name]) for x, b in zip(w, self.past))

        rho = c.from_atoms('density') + mixed('change')
        kinetic = None if self.last['kinetic'] is None else mixed('kinetic')
        held = sum(x * b['shells'] for x, b in zip(w, self.past))
        share = weights(D, new, known, lessons(D[:n, :n], self.projectors)[0])
        near, filled = self.past[int(np.argmin(D[new, :n]))], _filled(c)

        def states(j, p):
            """The nearest states, each turned by the mean projector into what it has become. Spare states follow all that are known."""
            if p.dimension <= FULL:
                return None
            one = states_from(c, p, near['crystal'], near['waves'][j], near['starts'][j])
            out = np.zeros_like(one)
            for x, b in zip(share.astype(np.float32), self.past):
                if abs(x) > LEAST:
                    y = states_from(c, p, b['crystal'], b['waves'][j], b['starts'][j])
                    z = y[:, :filled]
                    out[:, :filled] += z @ (x * (z.conj().T @ one[:, :filled]))
                    out[:, filled:] += y @ (x * (y.conj().T @ one[:, filled:]))
            return out

        each = each.worth(max(x.size for x in near['starts']))
        return rho, kinetic, held, list(each(states, range(len(points)), points)), miss


class Rooms:
    """How far one level was from another at every momentum the last time that somebody looked, and how much of that must be left."""

    def __init__(self):
        self.seen = {}

    @staticmethod
    def _name(c, k):
        return c.cutoff, c.spinor, *np.round(k, 9)

    def note(self, crystal, k, room):
        self.seen[self._name(crystal, k)] = room, crystal.cell, crystal.places - crystal.moved

    def left(self, crystal, k):
        """Hartree. Minus infinity where nobody has looked."""
        c = crystal
        if self._name(c, k) not in self.seen:
            return -math.inf
        room, cell, places = self.seen[self._name(c, k)]
        way = c.places - c.moved - places
        far = np.linalg.norm((way - np.rint(way)) @ c.cell, axis=1).max()
        strain = np.abs(np.linalg.solve(cell, c.cell) - np.eye(3)).max()
        return room - STEEP * far - STRAINED * strain


def _kind(crystal, k):
    """Arrangements of one kind can learn from each other. With an inversion centre the states are real numbers only as long as it stays where it is."""
    c = crystal
    centre = tuple(np.round(c.moved, 9)) if c.real_matrix else None
    return c.cutoff, c.spinor, centre, *np.round(k, 9).ravel()


def _filled(crystal):
    return math.ceil(crystal.electrons / crystal.holds - 1e-9)


def _grown(M, row):
    """The symmetric matrix M with one more row and column."""
    out = np.zeros((len(row),) * 2)
    out[:-1, :-1] = M
    out[-1] = out[:, -1] = row
    return out
