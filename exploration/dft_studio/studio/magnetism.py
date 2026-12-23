"""Magnetic order of a crystal: which way the moments point, how strongly they are coupled, and what follows from that.

The energies of several collinear arrangements are mapped onto the Heisenberg model

    H = - sum_{i<j} J_ij e_i . e_j - K sum_i (e_i . n)^2 ,      e_i: unit vectors along the moments,

so J > 0 favours parallel moments. From J follow an ordering temperature and the energies of the spin waves (magnons).
"""

import itertools

import numpy as np
from ase.geometry import minkowski_reduce
from ase.neighborlist import neighbor_list

from . import structures as S

KB = 8.617333262e-5  # eV/K
# Moments (Bohr magnetons) that a calculation starts from: high spin, since the iteration can lower a moment but hardly raise it.
# fmt: off
MOMENT = {
    'V': 2, 'Cr': 4, 'Mn': 5, 'Fe': 4, 'Co': 3, 'Ni': 2, 'Cu': 1, 'Ru': 2, 'Ir': 1, 'Os': 2, 'Re': 2,
    'Ce': 1, 'Pr': 2, 'Nd': 3, 'Pm': 4, 'Sm': 5, 'Eu': 7, 'Gd': 7, 'Tb': 6, 'Dy': 5, 'Ho': 4, 'Er': 3,
    'Tm': 2, 'Yb': 1, 'U': 2, 'Np': 3, 'Pu': 5,
}
# fmt: on
REACH = 11.0  # Angstrom: arrangements that agree in every shell up to here count as the same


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
    three dimensions: ([(element, element, distance)], index or None)."""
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
        out += [(str(a), str(b), float(np.mean(g))) for g in np.split(x, np.where(np.diff(x) > 0.03)[0] + 1)]
    out.sort(key=lambda k: k[2])
    joint = next(
        (s for s, k in enumerate(out) if _connected(len(m), *(x[d < k[2] + 0.02] for x in (i, j, D))) == 3),
        None,
    )
    return out, joint


def counts(at, keys, kinds=None):
    """N[s, i, j]: how many neighbours of kind j the magnetic atom i has in shell s of `keys`."""
    m = at[carriers(at, kinds)]
    sy = np.array(m.get_chemical_symbols())
    i, j, d = neighbor_list('ijd', m, max(k[2] for k in keys) + 0.05)
    N = np.zeros((len(keys), len(m), len(m)))
    for s, (a, b, x) in enumerate(keys):
        hit = (np.abs(d - x) < 0.05) & (((sy[i] == a) & (sy[j] == b)) | ((sy[i] == b) & (sy[j] == a)))
        np.add.at(N[s], (i[hit], j[hit]), 1)
    return N


def alignment(at, spins, keys, kinds=None):
    """For every shell the sum of e_i . e_j over the neighbours, averaged over the magnetic atoms."""
    e = np.sign(np.array(spins, float)[carriers(at, kinds)])
    return np.einsum('sij,i,j->s', counts(at, keys, kinds), e, e) / len(e)


def _stacking(at, spins, usual):
    """The simplest direction [hkl] of the usual cell (rows: its vectors) along which whole planes of equal spin follow each other, and
    their sequence, as in ('[1 1 1]', '↑↓'); or None."""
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
        w = sorted(map(abs, w)) if square else w  # in a cubic crystal these directions are all alike
        return f'[{" ".join(map(str, w))}]', ''.join('↑' if turn[(k + i) % n] > 0 else '↓' for i in range(n))
    return None


def orders(at, most=4, atoms=16, kinds=None):
    """Distinct collinear arrangements of the moments: the ferromagnet first, then those that differ most from each other.

    at: the crystal; its primitive cell is used. most: how many. atoms: largest cell to consider. kinds: the elements whose moments
    are arranged. -> [{name, note, atoms, spins, planes, net, cells}]"""
    prim = S.primitive(at)
    kinds = elements(prim) if kinds is None else kinds
    mag = carriers(prim, kinds)
    if not mag:
        return []
    keys, joint = shells(prim, kinds)
    size = counts(prim, keys, kinds).sum((1, 2)) / len(mag)
    found, seen = [], set()
    for n in range(1, 5):
        if n > 1 and n * len(prim) > atoms or n * len(mag) > 10:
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
                    found.append({'atoms': cell, 'spins': s, 'f': c, 'cells': n, 'net': float(v.sum()) / n})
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
        kind = 'Antiferromagnetic' if abs(o['net']) < 0.5 else 'Ferrimagnetic'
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
    return out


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
            {'pair': list(keys[j][:2]), 'd': keys[j][2], 'n': round(float(size[j]), 2), 'value': float(v)}
            for j, v in zip(use, sol[1:])
        ],
        'base': float(sol[0]),
        'misfit': float(np.abs(left).max()) if len(runs) > X.shape[1] else None,
        'skipped': [j for j in range(max(use)) if j not in use],
    }


class Heisenberg:
    """The model on the magnetic atoms of a cell. J: as returned by exchange(). moments: Bohr magnetons, signed."""

    def __init__(self, at, J, moments, pull=0.0):
        idx = [i for i, m in enumerate(moments) if m]
        self.m = np.array([moments[i] for i in idx], float)
        self.up = np.sign(self.m)
        self.S = np.abs(self.m) / 2  # spin of a moment with g = 2
        self.pull = pull  # K, eV: energy that turning a moment by 90 degrees costs
        self.at = at[idx]
        sy = np.array(self.at.get_chemical_symbols())
        far = max(j['d'] for j in J) + 0.1
        i, j, d, D = neighbor_list('ijdD', self.at, far)
        v = np.zeros(len(i))
        for x in J:
            a, b = x['pair']
            hit = (np.abs(d - x['d']) < 0.04) & (
                ((sy[i] == a) & (sy[j] == b)) | ((sy[i] == b) & (sy[j] == a))
            )
            v[hit] = x['value']
        self.i, self.j, self.v, self.D = i[v != 0], j[v != 0], v[v != 0], D[v != 0]

    def field(self, q):
        """J_ab(q) for a Cartesian q in 1/Angstrom (with the 2 pi)."""
        n = len(self.m)
        out = np.zeros((n, n), complex)
        np.add.at(out, (self.i, self.j), self.v * np.exp(1j * self.D @ q))
        return out

    def _grid(self, n):
        rec = 2 * np.pi * np.linalg.inv(self.at.cell[:]).T
        g = [(np.arange(k) + 0.5) / k - 0.5 for k in n]
        return np.stack(np.meshgrid(*g, indexing='ij'), -1).reshape(-1, 3) @ rec

    def dimensions(self):
        """In how many directions the couplings join the moments: 3 for a crystal, 2 for separate layers."""
        return _connected(len(self.m), self.i, self.j, self.D)

    def temperatures(self, n=14):
        """Ordering temperature in K, twice: mean field, which is too high because it ignores that neighbours fluctuate together, and
        the spherical model, which includes that and usually ends up slightly too low (simple cubic lattice, in units of J/k: mean field
        2.00, spherical 1.32, exact 1.44)."""
        small = [max(4, round(n * 4 / x)) for x in self.at.cell.lengths()]
        top = -np.inf
        for q in np.concatenate([self._grid(small), self._special()]):
            top = max(top, np.linalg.eigvalsh(self.field(q))[-1])
        if top <= 0:
            return {'mean_field': 0.0, 'spherical': 0.0}
        out = {'mean_field': float(top / 3 / KB), 'spherical': 0.0}
        if self.dimensions() == 3:
            W = []
            for k in (1, 2):  # the error of the grid falls like its spacing: extrapolate
                g = self._grid([x * k for x in small])
                W.append(
                    np.mean(
                        [np.trace(np.linalg.inv(top * np.eye(len(self.m)) - self.field(q))).real for q in g]
                    )
                    / len(self.m)
                )
            out['spherical'] = float(1 / (3 * KB * max(2 * W[1] - W[0], W[1])))
        return out

    def _special(self):
        rec = 2 * np.pi * np.linalg.inv(self.at.cell[:]).T
        g = np.array(list(itertools.product((0, 0.25, 1 / 3, 0.5), repeat=3)))
        return g @ rec

    def magnons(self, q):
        """Energies of the spin waves (eV) at Cartesian momenta q: classical moments that precess in each other's field.
        The second value is the largest growth rate: above zero, the arrangement is not the ground state of these couplings."""
        near = self.field(np.zeros(3)).real @ self.up
        E, grow = [], 0.0
        for x in q:
            D = (np.diag(near + 2 * self.pull * self.up) - self.up[:, None] * self.field(x)) / self.S[:, None]
            w = np.linalg.eigvals(D)
            grow = max(grow, float(np.abs(w.imag).max()))
            E.append(np.sort(np.abs(w.real)))
        return np.array(E), grow

    def soft(self, n=8):
        """Whether some spiral or other arrangement has a lower energy in the model: smallest eigenvalue of the stability matrix, eV."""
        near = self.field(np.zeros(3)).real @ self.up
        low = np.inf
        for q in np.concatenate(
            [self._grid([max(3, round(n * 4 / x)) for x in self.at.cell.lengths()]), self._special()]
        ):
            low = min(low, np.linalg.eigvalsh(np.diag(near * self.up) - self.field(q))[0])
        return float(low)
