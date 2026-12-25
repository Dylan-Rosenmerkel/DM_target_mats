"""Magnetic order of a crystal: which way the moments point, how strongly they are coupled, and what follows from that.

The energies of several collinear arrangements are mapped onto the Heisenberg model

    H = - sum_{i<j} J_ij e_i . e_j + sum_i e_i . A . e_i ,      e_i: unit vectors along the moments,

so J > 0 favours parallel moments, and the symmetric tensor A makes them prefer an axis or a plane. From J follow an ordering temperature and the energies of the spin waves (magnons).
"""

import functools
import itertools

import numpy as np
from ase import Atoms
from ase.geometry import minkowski_reduce
from ase.neighborlist import neighbor_list

from . import structures as S

KB = 8.617333262e-5  # eV/K
DIPOLE = 5.3681e-5  # mu_0 mu_B^2 / (4 pi), eV Angstrom^3
# Moments (Bohr magnetons) that a calculation starts from: high spin, since the iteration can lower a moment but hardly raise it.
# fmt: off
MOMENT = {
    'V': 2, 'Cr': 4, 'Mn': 5, 'Fe': 4, 'Co': 3, 'Ni': 2, 'Cu': 1, 'Ru': 2, 'Ir': 1, 'Os': 2, 'Re': 2,
    'Ce': 1, 'Pr': 2, 'Nd': 3, 'Pm': 4, 'Sm': 5, 'Eu': 7, 'Gd': 7, 'Tb': 6, 'Dy': 5, 'Ho': 4, 'Er': 3,
    'Tm': 2, 'Yb': 1, 'U': 2, 'Np': 3, 'Pu': 5,
}
# fmt: on
REACH = 11.0  # Angstrom: arrangements that agree in every shell up to here count as the same
EDGE = 0.005  # Angstrom: rounding of the distances within a shell; shells are at least 0.03 apart
MOST = 10  # moments in one cell: every one more doubles the number of patterns


def elements(at):
    """The elements whose moments are arranged: those with large ones if there are any (Mn in NiMnSb, Fe in CuFeS2), else all that can
    have one."""
    can = sorted({e for e in at.get_chemical_symbols() if e in MOMENT})
    return [e for e in can if MOMENT[e] >= 3] or can


def carriers(at, kinds=None):
    """Indices of the atoms that carry a moment. kinds: their elements; by default those of elements()."""
    kinds = elements(at) if kinds is None else kinds
    return [i for i, e in enumerate(at.get_chemical_symbols()) if e in kinds]


def supercells(n):
    """All distinct cells of n primitive cells, as integer matrices (Hermite normal form)."""
    for a in range(1, n + 1):
        if n % a:
            continue
        for b in range(1, n // a + 1):
            if (n // a) % b:
                continue
            c = n // a // b
            for d, e, f in itertools.product(range(a), range(a), range(b)):
                yield np.array([[a, 0, 0], [d, b, 0], [e, f, c]])


def _connected(n, i, j, D):
    """In how many directions the bonds (i, j, vector) join n atoms into an endless net: 3 for a crystal, 2 for separate layers."""
    if not len(D):
        return 0
    seen, todo, loops = {0: np.zeros(3)}, [0], [np.zeros(3)]
    while todo:
        a = todo.pop()
        for b, d in zip(j[i == a], D[i == a]):
            if b in seen:
                loops.append(seen[a] + d - seen[b])
            else:
                seen[b] = seen[a] + d
                todo.append(b)
    if len(seen) < n:
        return 0
    return int(np.linalg.matrix_rank(np.array(loops), tol=0.05))


def shells(at, kinds=None):
    """The shells of neighbours among the atoms that carry a moment, nearest first, and the first one with which they form a net in
    three dimensions: ([(element, element, average distance, shortest, longest)], index or None)."""
    m = at[carriers(at, kinds)]
    sy = np.array(m.get_chemical_symbols())
    for reach in (REACH, 1.5 * REACH, 2 * REACH):
        i, j, d, D = neighbor_list('ijdD', m, reach)
        if _connected(len(m), i, j, D) == 3:
            break
    else:
        near = d < REACH
        i, j, d, D = i[near], j[near], d[near], D[near]
    pairs = np.sort(np.stack([sy[i], sy[j]]), axis=0)
    out = []
    for a, b in sorted(set(zip(*pairs))):
        x = np.sort(d[(pairs[0] == a) & (pairs[1] == b)])
        out += [
            (str(a), str(b), float(np.mean(g)), float(g[0]), float(g[-1]))
            for g in np.split(x, np.where(np.diff(x) > 0.03)[0] + 1)
        ]
    out.sort(key=lambda k: k[2])
    joint = next(
        (s for s, k in enumerate(out) if _connected(len(m), *(x[d < k[4] + EDGE] for x in (i, j, D))) == 3),
        None,
    )
    return out, joint


def counts(at, keys, kinds=None):
    """N[s, i, j]: how many neighbours of kind j the magnetic atom i has in shell s of `keys`."""
    m = at[carriers(at, kinds)]
    sy = np.array(m.get_chemical_symbols())
    i, j, d = neighbor_list('ijd', m, max(k[4] for k in keys) + EDGE)
    N = np.zeros((len(keys), len(m), len(m)))
    for s, (a, b, _, low, high) in enumerate(keys):
        there = (d > low - EDGE) & (d < high + EDGE)
        hit = there & (((sy[i] == a) & (sy[j] == b)) | ((sy[i] == b) & (sy[j] == a)))
        np.add.at(N[s], (i[hit], j[hit]), 1)
    return N


def alignment(at, spins, keys, kinds=None):
    """For every shell the sum of e_i . e_j over the neighbours, averaged over the magnetic atoms."""
    e = np.sign(np.array(spins, float)[carriers(at, kinds)])
    return np.einsum('sij,i,j->s', counts(at, keys, kinds), e, e) / len(e)


def _stacking(at, spins, usual):
    """The simplest direction [hkl] of the usual cell (rows: its vectors) along which whole planes of equal spin follow each other, and
    their sequence, as in ((1, 1, 1), True, '↑↓'), where True stands for a cubic cell; or None."""
    idx = [i for i, s in enumerate(spins) if s]
    x, s = at.positions[idx], np.sign([spins[i] for i in idx])
    rec = np.linalg.inv(usual).T
    ways = [w for w in itertools.product((0, 1, -1, 2, -2), repeat=3) if next((v for v in w if v), 0) > 0]
    for w in sorted(ways, key=lambda w: (sum(map(abs, w)), max(map(abs, w)), [-v for v in w])):
        g = np.array(w) @ rec
        period = 0.0  # heights repeat with the largest common divisor of the heights of the lattice vectors
        for v in np.abs(at.cell[:] @ g):
            while v > 1e-3:
                period, v = v, period % v if period % v < v - 1e-3 else 0.0
        h = (x @ g) % period
        h[h > period - 1e-3] = 0
        o = np.argsort(h)
        planes = np.split(s[o], np.where(np.diff(h[o]) > 0.05 * np.linalg.norm(g))[0] + 1)
        if len(planes) < 2 or any(len(set(p)) > 1 for p in planes):
            continue
        turn = [p[0] for p in planes]
        N = len(turn)
        n = next(n for n in range(1, N + 1) if N % n == 0 and turn[:n] * (N // n) == turn)
        k = next((k for k in range(n) if turn[k] > 0 and turn[k - 1 if k else n - 1] < 0), 0)
        square = np.allclose(usual @ usual.T, np.eye(3) * (usual[0] @ usual[0]), atol=1e-3)
        return w, square, ''.join('↑' if turn[(k + i) % n] > 0 else '↓' for i in range(n))
    return None


def orders(at, most=4, atoms=16, kinds=None):
    """Distinct collinear arrangements of the moments: the ferromagnet first, then those that differ most from each other.

    at: the crystal; its primitive cell is used. most: how many. atoms: largest cell to consider. kinds: the elements whose moments
    are arranged. -> ({name, note, atoms, spins, planes, net, cells}, ...); the result is remembered, so do not change it."""
    return _orders(
        at.cell[:].tobytes(), at.positions.tobytes(), tuple(at.numbers), most, atoms, kinds and tuple(kinds)
    )


@functools.lru_cache(maxsize=64)
def _orders(cell, positions, numbers, most, atoms, kinds):
    at = Atoms(
        numbers=numbers,
        cell=np.frombuffer(cell).reshape(3, 3),
        positions=np.frombuffer(positions).reshape(-1, 3),
        pbc=True,
    )
    prim = S.primitive(at)
    kinds = elements(prim) if kinds is None else kinds
    mag = carriers(prim, kinds)
    if not mag:
        return ()
    keys, joint = shells(prim, kinds)
    size = counts(prim, keys, kinds).sum((1, 2)) / len(mag)
    found, seen = [], set()
    for n in range(1, 5):
        if n > 1 and n * len(prim) > atoms or n * len(mag) > MOST:
            break
        m = n * len(mag)
        e = 1.0 - 2 * (
            (np.arange(2 ** (m - 1))[:, None] >> np.arange(m)[::-1]) & 1
        )  # every pattern, first moment up
        for M in supercells(n):
            cell = _supercell(prim, M)
            on = carriers(cell, kinds)
            sy = np.array(cell.get_chemical_symbols())[on]
            whole = np.all([np.abs(e[:, sy == k].sum(1)) == (sy == k).sum() for k in kinds], axis=0)
            use = e[
                (np.abs(e.sum(1)) < 0.5) | whole
            ]  # no net moment, or each element ferromagnetic by itself
            f = np.einsum('sij,ni,nj->ns', counts(cell, keys, kinds), use, use) / len(sy) / size
            for v, c in zip(use, f):
                k = tuple(np.round(c, 3) + 0.0)
                if k not in seen:
                    seen.add(k)
                    s = np.zeros(len(cell))
                    s[on] = v
                    # moments of different elements differ in size and do not cancel
                    found.append(
                        {
                            'atoms': cell,
                            'spins': s,
                            'f': c,
                            'cells': n,
                            'net': float(v.sum()) / n,
                            'cancel': all(abs(v[sy == e].sum()) < 0.5 for e in kinds),
                        }
                    )
    if not found:  # too many moments to go through every pattern
        spins = np.zeros(len(prim))
        spins[mag] = 1
        found = [
            {
                'atoms': prim,
                'spins': spins,
                'f': np.ones(len(keys)),
                'cells': 1,
                'net': float(len(mag)),
                'cancel': False,
            }
        ]
    first = next(o for o in found if (o['f'] > 0.999).all())
    chosen = [first]

    def take(score):
        """The arrangement with the smallest score joins the list, unless it is there; small cells win a draw."""
        best = min(found, key=lambda o: (*np.round(np.atleast_1d(score(o['f'])), 3), o['cells']))
        if len(chosen) < most and not any(o is best for o in chosen):
            chosen.append(best)

    near = min(3, len(size))
    take(lambda f: (f[0], -f[1:near].sum()))  # nearest neighbours antiparallel, the rest parallel if possible
    if joint:  # layers or chains that are ferromagnetic in themselves and alternate
        take(lambda f: (-f[:joint].min(), f[joint]))
    take(lambda f: f[:near].sum())  # as many near neighbours antiparallel as possible
    for j in range(1, len(size)):  # one shell after the other: only this one antiparallel
        take(lambda f, j=j: (f[j], -f[:j].sum()))
    usual = S.conventional(prim).cell[:]
    out = []
    for o in chosen:
        w = _stacking(o['atoms'], o['spins'], usual) if o is not first else None
        if w:
            (*way,), cubic, sequence = w
            if cubic:  # directions like [1 1 1] and [1 1 -1] are alike: turn the crystal so that the usual one is meant
                order = np.argsort(np.abs(way), kind='stable')
                turn = np.eye(3)[order] * np.where(np.array(way)[order] < 0, -1, 1)[:, None]
                o['atoms'].set_cell(o['atoms'].cell[:] @ turn.T, scale_atoms=True)
                way = np.abs(np.array(way)[order])
            w = f'[{" ".join(map(str, way))}]', sequence
        kind = 'Antiferromagnetic' if o['cancel'] else 'Ferrimagnetic'
        against = [
            f'{(1 - f) / 2 * m:.3g} of {m:.3g} {t} neighbours'
            for f, m, t in zip(o['f'], size, ('nearest', 'second'))
        ]
        out.append(
            {
                'name': 'Ferromagnetic' if o is first else kind + (f' {w[0]} {w[1]}' if w else ''),
                'note': 'All moments point the same way.'
                if o is first
                else f'Antiparallel: {", ".join(against)}.',
                'atoms': o['atoms'],
                'spins': o['spins'].tolist(),
                'planes': w,
                'net': o['net'],
                'cells': o['cells'],
            }
        )
    return tuple(out)


def _supercell(prim, M):
    """The cell with lattice vectors M . (a, b, c), its atoms in a compact shape."""
    from ase.build import make_supercell

    if round(abs(np.linalg.det(M))) == 1:
        return prim.copy()
    red = minkowski_reduce(M @ prim.cell[:])[0]
    P = np.round(red @ np.linalg.inv(prim.cell[:])).astype(int)
    if np.linalg.det(P) < 0:
        P = -P
    c = make_supercell(prim, P)
    c.wrap()
    return c


def smallest(at, moments):
    """The smallest cell that holds an arrangement, not turned in space: (atoms, moments). With zero moments: that of the crystal."""
    kinds = {}
    labels = [
        kinds.setdefault((int(z), round(float(m), 3)), len(kinds) + 1) for z, m in zip(at.numbers, moments)
    ]
    r = S.spglib.standardize_cell(
        (at.cell[:], at.get_scaled_positions(), labels), to_primitive=True, no_idealize=True, symprec=1e-3
    )
    if r is None:
        return at, np.array(moments, float)
    kinds = list(kinds)
    return (
        Atoms(numbers=[kinds[k - 1][0] for k in r[2]], cell=r[0], scaled_positions=r[1], pbc=True),
        np.array([kinds[k - 1][1] for k in r[2]]),
    )


def rotations(at, spins, crystal=True):
    """The rotations (Cartesian) that map an arrangement onto itself, or onto the one with every moment turned round.

    crystal: all of them, also when `at` is a larger cell than the arrangement needs. Otherwise only those that keep this cell, which are the
    ones that a calculation in it with its grid of k-points respects."""
    if crystal:
        at, spins = smallest(at, np.sign(spins))
    ops = S.spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    f, s = at.get_scaled_positions(), np.sign(spins)
    C = at.cell[:].T
    out = []
    for r, t in zip(ops['rotations'], ops['translations']):
        d = (f @ r.T + t)[:, None] - f[None]
        image = np.linalg.norm((d - np.round(d)) @ at.cell[:], axis=2).argmin(axis=1)
        if np.array_equal(s[image], s) or np.array_equal(s[image], -s):
            out.append(C @ r @ np.linalg.inv(C))
    return list({np.round(r, 6).tobytes(): r for r in out}.values())


def directions(at, spins):
    """Axes to try for the moments of an arrangement: [(name, Cartesian unit vector)], one of each kind that is equal in this cell. Some may
    be equal in the crystal but not in the cell; how far their energies differ then shows the numerical error."""
    usual = S.conventional(at).cell[:]
    n = S.analyse(at)['spacegroup'] or 1
    faces = [(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, -1, 0), (1, 0, -1), (0, 1, -1)]
    ways = [(0, 0, 1), (1, 0, 0), (0, 1, 0)]
    if n >= 195:
        ways += [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1), *faces]
    elif n >= 143:
        ways += [(1, 1, 0), (1, 2, 0), (2, 1, 0), (1, -1, 0)]
    elif n >= 75:
        ways += [(1, 1, 0), (1, -1, 0)]
    turns, out = rotations(at, spins, crystal=False), []
    for w in ways:
        v = np.array(w) @ usual
        v /= np.linalg.norm(v)
        if not any(abs(abs(v @ r @ u) - 1) < 1e-4 for _, u in out for r in turns):
            out.append((f'[{" ".join(map(str, w))}]', v))
    return out


def dipole_tensor(at, moments, reach=45.0):
    """T (eV per cell): the energy of the magnetic dipoles in each other's field is n.T.n when the moments (Bohr magnetons, signed) lie
    along the unit vector n. The sum runs over a sphere with a soft edge, which leaves out the field of the surface of a ferromagnet."""
    idx = [i for i, m in enumerate(moments) if abs(m) > 1e-3]
    m, x = np.array(moments, float)[idx], at.positions[idx]
    apart = 1 / np.linalg.norm(np.linalg.inv(at.cell.complete()[:]), axis=0)  # distance of the lattice planes
    far = np.where(
        at.pbc, np.ceil(reach / apart) + np.ceil(np.ptp(at.get_scaled_positions(wrap=False), axis=0)), 0
    )
    steps = np.stack(np.meshgrid(*[np.arange(-n, n + 1) for n in far], indexing='ij'), -1).reshape(-1, 3)
    cells = steps @ at.cell.complete()[:]
    cells = cells[np.linalg.norm(cells, axis=1) < reach + np.linalg.norm(np.ptp(x, axis=0))]
    T = np.zeros((3, 3))
    for i, j in np.ndindex(len(x), len(x)):
        D = cells + x[j] - x[i]
        d = np.linalg.norm(D, axis=1)
        D, d = D[(near := (d > 1e-6) & (d < reach))], d[near]
        edge = np.where(d < 0.6 * reach, 1.0, np.cos(np.pi / 2 * (d / reach - 0.6) / 0.4) ** 2)
        w = m[i] * m[j] * edge / d**3
        T += w.sum() * np.eye(3) - 3 * (D * (w / d**2)[:, None]).T @ D
    return DIPOLE / 2 * T


def tensor(at, spins, ways, energies):
    """The symmetric T, without its average, for which n.T.n + constant comes closest to the energies found for some directions n. Directions
    that the symmetry of the arrangement makes equal are added first; in a cubic ferromagnet nothing is then left of T."""
    N, E = [], []
    turns = rotations(at, spins)
    for v, e in zip(ways, energies):
        for r in turns:
            N.append(r @ np.array(v))
            E.append(e)
    N, E = np.array(N), np.array(E)
    pairs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    X = np.column_stack([N[:, a] * N[:, b] * (1 if a == b else 2) for a, b in pairs])
    x = np.linalg.lstsq(X, E - E.mean(), rcond=None)[0]
    T = np.zeros((3, 3))
    for (a, b), v in zip(pairs, x):
        T[a, b] = T[b, a] = v
    return T - np.eye(3) * np.trace(T) / 3


def equal_ways(at, spins, ways):
    """Groups of directions (lists of indices) that the symmetry of the arrangement makes equal."""
    turns, groups = rotations(at, spins), []
    for i, v in enumerate(ways):
        for g in groups:
            if any(abs(abs(v @ r @ ways[g[0]]) - 1) < 1e-4 for r in turns):
                g.append(i)
                break
        else:
            groups.append([i])
    return groups


def name_axis(v, usual):
    """'[1 1 0]' for a direction, in multiples of the edges of the usual cell; with 'about' when no small numbers fit."""
    best = None
    for w in itertools.product(range(-3, 4), repeat=3):
        if next((x for x in w if x), 0) <= 0 or np.gcd.reduce(w) != 1:
            continue
        u = np.array(w) @ usual
        a = float(np.degrees(np.arccos(min(1.0, abs(u @ v) / np.linalg.norm(u) / np.linalg.norm(v)))))
        if (
            best is None or a + sum(map(abs, w)) < best[0] - 1e-6
        ):  # one degree weighs as much as one step in the numbers
            best = (a + sum(map(abs, w)), a, w)
    return ('' if best[1] < 1.5 else 'about ') + f'[{" ".join(map(str, best[2]))}]'


# ---- from energies to exchange constants
def exchange(runs, most=3, kinds=None):
    """Exchange constants from the energies of several arrangements.

    runs: [{atoms, spins, energy}], energies in eV per cell. -> {J: [{pair, d, n, value}] with values in eV, base, misfit (eV per
    magnetic atom, None when there are as many unknowns as energies), used} or None when fewer than two arrangements differ."""
    keys, _ = shells(runs[0]['atoms'], kinds)
    rows = np.array([alignment(r['atoms'], r['spins'], keys, kinds) for r in runs])
    size = counts(runs[0]['atoms'], keys, kinds).sum((1, 2)) / len(carriers(runs[0]['atoms'], kinds))
    e = np.array([r['energy'] / len(carriers(r['atoms'], kinds)) for r in runs])
    use = []
    for j in range(len(keys)):  # the nearest shells that the arrangements can tell apart
        if len(use) >= min(most, len(runs) - 1):
            break
        X = np.column_stack([np.ones(len(runs)), -rows[:, [*use, j]] / 2])
        if np.linalg.matrix_rank(X, tol=1e-6) == X.shape[1]:
            use.append(j)
    if not use:
        return None
    X = np.column_stack([np.ones(len(runs)), -rows[:, use] / 2])
    sol, *_ = np.linalg.lstsq(X, e, rcond=None)
    left = X @ sol - e
    return {
        'J': [
            {
                'pair': list(keys[j][:2]),
                'd': keys[j][2],
                'within': list(keys[j][3:]),
                'n': round(float(size[j]), 2),
                'value': float(v),
            }
            for j, v in zip(use, sol[1:])
        ],
        'base': float(sol[0]),
        'misfit': float(np.abs(left).max()) if len(runs) > X.shape[1] else None,
        'skipped': [j for j in range(max(use)) if j not in use],
    }


class Heisenberg:
    """The model on the magnetic atoms of a cell. J: as returned by exchange(), where `within` may be missing. moments: Bohr magnetons, signed."""

    def __init__(self, at, moments, J, pull=(0.0, 0.0)):
        idx = [i for i, m in enumerate(moments) if m]
        self.m = np.array([moments[i] for i in idx], float)
        self.up = np.sign(self.m)
        self.S = np.abs(self.m) / 2  # spin of a moment with g = 2
        self.pull = (
            pull  # eV: what it costs to turn a moment by 90 degrees, for the two directions across its axis
        )
        self.at = at[idx]
        sy = np.array(self.at.get_chemical_symbols())
        shell = [x.get('within') or (x['d'] - 0.02, x['d'] + 0.02) for x in J]
        far = max(high for _, high in shell) + EDGE
        i, j, d, D = neighbor_list('ijdD', self.at, far)
        v = np.zeros(len(i))
        for x, (low, high) in zip(J, shell):
            a, b = x['pair']
            there = (d > low - EDGE) & (d < high + EDGE)
            hit = there & (((sy[i] == a) & (sy[j] == b)) | ((sy[i] == b) & (sy[j] == a)))
            v[hit] = x['value']
        self.i, self.j, self.v, self.D = i[v != 0], j[v != 0], v[v != 0], D[v != 0]
        self.pick = np.eye(len(self.m) ** 2)[
            self.i * len(self.m) + self.j
        ]  # which pair of atoms a bond belongs to

    def field(self, q):
        """J_ab(q) for Cartesian momenta q[..., 3] in 1/Angstrom (with the 2 pi) -> [..., a, b]."""
        n, q = len(self.m), np.asarray(q, float)
        phase = self.v * np.exp(1j * q.reshape(-1, 3) @ self.D.T)
        return (phase @ self.pick).reshape(*q.shape[:-1], n, n)

    def _grid(self, n):
        rec = 2 * np.pi * np.linalg.inv(self.at.cell[:]).T
        g = [(np.arange(k) + 0.5) / k - 0.5 for k in n]
        return np.stack(np.meshgrid(*g, indexing='ij'), -1).reshape(-1, 3) @ rec

    def dimensions(self):
        """In how many directions the couplings join the moments: 3 for a crystal, 2 for separate layers."""
        return _connected(len(self.m), self.i, self.j, self.D)

    def temperatures(self, n=14, quantum=False):
        """Ordering temperature in K, twice: mean field, which is too high because it ignores that neighbours fluctuate together, and
        the spherical model, which includes that and usually ends up slightly too low (simple cubic lattice, in units of J/k: mean field
        2.00, spherical 1.32, exact 1.44).
        quantum: the moments are spins S on their atoms. Fluctuating, such a spin counts as S(S + 1), not S^2, and all temperatures rise
        by 1 + 1/S."""
        f = np.sqrt(1 + 1 / self.S) if quantum else np.ones(len(self.S))
        f = np.outer(f, f)
        small = [max(4, round(n * 4 / x)) for x in self.at.cell.lengths()]
        q = np.concatenate([self._grid(small), self._special()])
        top = np.linalg.eigvalsh(f * self.field(q)).max()
        if top <= 0:
            return {'mean_field': 0.0, 'spherical': 0.0}
        out = {'mean_field': float(top / 3 / KB), 'spherical': 0.0}
        if self.dimensions() == 3:
            W = []
            for k in (1, 2):  # the error of the grid falls like its spacing: extrapolate
                w = np.linalg.eigvalsh(f * self.field(self._grid([x * k for x in small])))
                W.append(
                    np.mean(1 / np.maximum(top - w, 1e-6 * top))
                )  # huge when many orders have the same energy
            out['spherical'] = float(1 / (3 * KB * max(2 * W[1] - W[0], W[1])))
        return out

    def _special(self):
        rec = 2 * np.pi * np.linalg.inv(self.at.cell[:]).T
        g = np.array(list(itertools.product((0, 0.25, 1 / 3, 0.5), repeat=3)))
        return g @ rec

    def magnons(self, q):
        """Energies of the spin waves (eV) at Cartesian momenta q: classical moments that precess in each other's field.
        The second value is the largest growth rate: above zero, the arrangement is not the ground state of these couplings."""
        base = np.diag(self.field(np.zeros(3)).real @ self.up * self.up) - self.field(q)
        turn = np.diag(self.up / self.S)
        x, y = (turn @ (base + 2 * k * np.eye(len(self.m))) for k in self.pull)
        w = np.sqrt(np.linalg.eigvals(x @ y).astype(complex))
        return np.sort(w.real, axis=-1), float(np.abs(w.imag).max())

    def soft(self, n=8):
        """Whether some spiral or other arrangement has a lower energy in the model: smallest eigenvalue of the stability matrix, eV."""
        near = self.field(np.zeros(3)).real @ self.up
        q = [self._grid([max(3, round(n * 4 / x)) for x in self.at.cell.lengths()]), self._special()]
        return float(np.linalg.eigvalsh(np.diag(near * self.up) - self.field(np.concatenate(q))).min())
