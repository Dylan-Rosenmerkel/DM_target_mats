"""Forces learned from a DFT calculation while it runs.

A molecular-dynamics run asks for the forces thousands of times, on arrangements that resemble each other. Here every atom is described by the density of
its neighbours, and the energy of the crystal is a sum of atomic energies that depend smoothly on that description:

    c[species, n, lm] = sum over neighbours of g_n(r) Y_lm(direction)          expansion of the neighbour density
    x = (c[.., l=0], c_l c_l')                                                 rotation-invariant: who is near, and at which angles
    E = sum over atoms i and reference atoms m of  w_m (x_i . x_m)^4           x of length one; m has the element of i

The weights w follow from the energies and forces of all DFT calculations so far (linear least squares with a prior: a sparse Gaussian process, as in
Bartok et al., Phys. Rev. Lett. 104, 136403 (2010) and Jinnouchi et al., Phys. Rev. B 100, 014105 (2019)). Forces are exact derivatives of E.

An atom whose surroundings resemble none of the references is new: OnTheFly then asks DFT, learns from the answer and goes on. It also asks from time to
time without a reason, compares, and moves its limit accordingly. Needs numpy, scipy and ASE only; a job gets a copy of this file."""

import itertools
import json
import math

import numpy as np
from ase.calculators.calculator import Calculator, all_changes
from scipy.linalg import cholesky, solve_triangular
from scipy.sparse import csr_matrix

POWER = 4  # of the similarity of two atoms
SKIN = 0.6  # A: how much further than the cutoff a list of pairs reaches; it serves until an atom has moved by half of that
LISTS = 12  # kept at a time: the pictures of a path take turns


# ---------------------------------------------------------------- real spherical harmonics from polynomials
def _harmonics(l):
    """Orthonormal harmonic polynomials of degree l: (exponents [term, 3], coefficients [term, 2l + 1])."""
    terms = [(i, j, l - i - j) for i in range(l + 1) for j in range(l + 1 - i)]
    double = lambda n: math.prod(range(n, 0, -2)) if n > 0 else 1  # noqa: E731

    def mean(e):  # of x^a y^b z^c over the unit sphere
        return 0.0 if any(v % 2 for v in e) else math.prod(double(v - 1) for v in e) / double(sum(e) + 1)

    lower = {
        t: n for n, t in enumerate((i, j, l - 2 - i - j) for i in range(l - 1) for j in range(l - 1 - i))
    }
    laplace = np.zeros((max(1, len(lower)), len(terms)))
    for n, t in enumerate(terms):
        for v in range(3):
            if t[v] > 1:
                laplace[lower[tuple(x - 2 * (u == v) for u, x in enumerate(t))], n] = t[v] * (t[v] - 1)
    _, s, vh = np.linalg.svd(laplace)
    free = vh[(s > 1e-10).sum() :].T  # those without a Laplacian
    gram = np.array([[mean([a + b for a, b in zip(p, q)]) for q in terms] for p in terms])
    L = np.linalg.cholesky(free.T @ gram @ free)
    return np.array(terms), free @ np.linalg.inv(L).T


class Angular:
    """Y_lm of unit vectors for l = 0 .. lmax and their gradients at distance one."""

    def __init__(self, lmax):
        self.parts = [_harmonics(l) for l in range(lmax + 1)]
        self.l = np.concatenate([[l] * (2 * l + 1) for l in range(lmax + 1)])
        self.lmax = lmax

    def __call__(self, n):
        power = np.ones((self.lmax + 1, *n.shape))  # [exponent, vector, direction]
        for k in range(1, self.lmax + 1):
            power[k] = power[k - 1] * n
        Y, dY = [], []
        for l, (e, c) in enumerate(self.parts):
            x, y, z = (power[e[:, v], :, v].T for v in range(3))
            value = (x * y * z) @ c
            slope = []
            for v, (a, b) in enumerate(((y, z), (x, z), (x, y))):
                slope.append((e[:, v] * power[np.maximum(e[:, v] - 1, 0), :, v].T * a * b) @ c)
            Y.append(value)
            dY.append(np.stack(slope, -1) - l * value[..., None] * n[:, None, :])
        return np.concatenate(Y, axis=1), np.concatenate(dY, axis=1)


# ---------------------------------------------------------------- what an atom sees
class Surroundings:
    """Descriptions of all atoms of one arrangement, and what is needed to turn their slopes into forces."""

    def __init__(self, space, cell, pbc, positions, kinds):
        self.space, self.kinds, self.volume = space, kinds, abs(np.linalg.det(cell))
        i, j, d = space.neighbours(cell, pbc, positions)
        r = np.linalg.norm(d, axis=1)
        order = np.lexsort((kinds[j], i))
        self.i, self.j, self.d, self.r = i[order], j[order], d[order], r[order]
        n = self.d / self.r[:, None]
        N, P, S = len(kinds), len(self.i), space.species
        self.g, self.dg = space.radial(self.r)
        self.Y, slope = space.angular(n)
        self.dY = slope / self.r[:, None, None]
        self.n = n
        self.group = self.i * S + kinds[self.j]  # which atom looks at which element
        B = (self.g[:, :, None] * self.Y[:, None, :]).reshape(P, -1)
        gather = csr_matrix((np.ones(P), (self.group, np.arange(P))), shape=(N * S, P))
        self.c = (gather @ B).reshape(N, S * space.nmax, -1)  # [atom, element and n, lm]
        self.x, self.length = space.describe(self.c, kinds)

    def pull(self, A):
        """dE/dd for every pair from A = dE/dc [atom, element and n, lm]."""
        S, nmax = self.space.species, self.space.nmax
        A = A.reshape(len(self.kinds) * S, nmax, -1)[self.group]
        along = np.einsum('pnm,pn,pm->p', A, self.dg, self.Y, optimize=True)
        across = np.einsum('pm,pmv->pv', np.einsum('pnm,pn->pm', A, self.g), self.dY)
        return along[:, None] * self.n + across

    def spread(self, f):
        """Forces on the atoms and stress from dE/dd of the pairs."""
        N = len(self.kinds)
        F = np.zeros((N, 3))
        for v in range(3):
            F[:, v] = np.bincount(self.i, f[:, v], N) - np.bincount(self.j, f[:, v], N)
        return F, self.d.T @ f / self.volume


class Space:
    """How atoms are described: elements, reach, number of radial functions, highest angular momentum."""

    def __init__(self, species, cutoff=5.5, nmax=8, lmax=4, pairs=0.1):
        self.species, self.cutoff, self.nmax, self.lmax, self.pairs = species, cutoff, nmax, lmax, pairs
        self.angular = Angular(lmax)
        self.where = [np.flatnonzero(self.angular.l == l) for l in range(lmax + 1)]
        self.scale = None  # typical length of the two parts of a description, for each element
        self.lists = []  # pairs of the last arrangements, a little beyond the cutoff

    def radial(self, r):
        """g_n(r) and their slopes: standing waves that end smoothly at the cutoff."""
        q = np.arange(1, self.nmax + 1) * np.pi / self.cutoff
        x = r[:, None] * q
        wave, dwave = np.sin(x) / r[:, None], q * np.cos(x) / r[:, None] - np.sin(x) / r[:, None] ** 2
        t = 1 - (r / self.cutoff) ** 2
        end, dend = (t**2)[:, None], (-4 * t * r / self.cutoff**2)[:, None]
        return wave * end, dwave * end + wave * dend

    def neighbours(self, cell, pbc, positions):
        """All pairs closer than the cutoff, periodic copies included: (atom, neighbour, vector between them).
        Between two questions atoms move little, so the pairs are looked up in a list that reaches further than needed."""
        for old in self.lists:
            if (
                old['x'].shape == positions.shape
                and np.array_equal(old['cell'], cell)
                and np.array_equal(old['pbc'], pbc)
                and ((positions - old['x']) ** 2).sum(axis=1).max() < (SKIN / 2) ** 2
            ):
                break
        else:
            old = self._list(np.array(cell), np.array(pbc), positions.copy())
            self.lists = [old, *self.lists[: LISTS - 1]]
        i, j = old['i'], old['j']
        d = positions[j] - positions[i] + old['copy']
        near = np.flatnonzero(np.einsum('pv,pv->p', d, d) < self.cutoff**2)
        return i[near], j[near], d[near]

    def _list(self, cell, pbc, positions):
        """Pairs closer than the cutoff plus SKIN, with the vector to the copy of the neighbour that is meant."""
        far = self.cutoff + SKIN
        reach = [
            int(np.ceil(far / h)) if p else 0
            for h, p in zip(1 / np.linalg.norm(np.linalg.inv(cell), axis=0), pbc)
        ]
        shift = -(np.floor(positions @ np.linalg.inv(cell)) * pbc) @ cell
        wrapped = positions + shift
        images = np.array(list(itertools.product(*[range(-k, k + 1) for k in reach]))) @ cell
        d = wrapped[None, :, None] + images[None, None] - wrapped[:, None, None]  # [atom, neighbour, copy]
        r2 = (d**2).sum(axis=3)
        own = (np.abs(images).max(axis=1) < 1e-9)[None, None] & np.eye(len(positions), dtype=bool)[:, :, None]
        i, j, m = np.nonzero((r2 < far**2) & ~own)
        return {
            'cell': cell,
            'pbc': pbc,
            'x': positions,
            'i': i,
            'j': j,
            'copy': images[m] + shift[j] - shift[i],
        }

    def describe(self, c, kinds):
        """Unit vectors x [atom, component] and their lengths before that."""
        two = c[:, :, 0]
        three = [np.einsum('iam,ibm->iab', c[:, :, w], c[:, :, w]) / math.sqrt(len(w)) for w in self.where]
        three = np.stack(three, axis=1).reshape(len(c), -1)
        if self.scale is None:
            self.scale = np.ones((self.species, 2))
            for s in set(kinds.tolist()):
                self.scale[s] = [np.linalg.norm(x[kinds == s], axis=1).mean() for x in (two, three)]
        a = math.sqrt(self.pairs) / self.scale[kinds, 0, None]
        b = math.sqrt(1 - self.pairs) / self.scale[kinds, 1, None]
        x = np.concatenate([a * two, b * three], axis=1)
        length = np.linalg.norm(x, axis=1)
        return x / length[:, None], length

    def back(self, at, g):
        """From the slope g = dE/dx [atom, component] (at right angles to x) to dE/dc."""
        N, a, n = len(at.kinds), at.c.shape[1], at.c.shape[1]
        g = g / at.length[:, None]
        A = np.zeros_like(at.c)
        two = g[:, :a] * math.sqrt(self.pairs) / self.scale[at.kinds, 0, None]
        three = g[:, a:].reshape(N, self.lmax + 1, a, n) * (
            math.sqrt(1 - self.pairs) / self.scale[at.kinds, 1, None, None, None]
        )
        A[:, :, 0] = two
        for l, w in enumerate(self.where):
            A[:, :, w] += 2 / math.sqrt(len(w)) * three[:, l] @ at.c[:, :, w]
        return A


# ---------------------------------------------------------------- the model
class Model:
    """Energies and forces from a set of reference atoms. learn() adds one DFT calculation and fits all weights again."""

    def __init__(
        self, elements, cutoff=5.5, nmax=8, lmax=4, noise=0.02, energy_noise=0.002, most=600, slack=0.0
    ):
        """noise: eV/A, energy_noise: eV per atom; the accuracy asked of the fit. slack: the part by which a force may be off on top of that, so
        that arrangements far from rest do not spoil the fit near it. most: references of each element."""
        self.elements = list(elements)
        self.space = Space(len(self.elements), cutoff, nmax, lmax)
        self.noise, self.energy_noise, self.most, self.slack = noise, energy_noise, most, slack
        self.x = [np.zeros((0, 0)) for _ in self.elements]  # references of each element
        self.weights, self.offset, self.data = None, 0.0, []

    def look(self, atoms):
        kinds = np.array([self.elements.index(s) for s in atoms.get_chemical_symbols()])
        return Surroundings(self.space, atoms.cell[:], atoms.pbc, atoms.positions, kinds)

    def predict(self, at):
        """(energy, forces, stress 3x3)"""
        g, E = np.zeros_like(at.x), self.offset * len(at.kinds)
        for s, (X, w) in enumerate(zip(self.x, self.split(self.weights))):
            own = np.flatnonzero(at.kinds == s)
            u = at.x[own] @ X.T
            k = u ** (POWER - 1)
            E += float(((k * u) @ w).sum())
            slope = POWER * k * w
            g[own] = slope @ X - (slope * u).sum(axis=1)[:, None] * at.x[own]
        F, stress = at.spread(at.pull(self.space.back(at, g)))
        return E, F, stress

    def novelty(self, at):
        """For every atom, the part of its description that the references cannot express: 0 (known) to 1 (never seen)."""
        out = np.ones(len(at.kinds))
        for s, X in enumerate(self.x):
            own = np.flatnonzero(at.kinds == s)
            if len(own) and len(X):
                k = (X @ at.x[own].T) ** POWER
                out[own] = 1 - (solve_triangular(self.L[s], k, lower=True) ** 2).sum(axis=0)
        return np.maximum(out, 0)

    def split(self, w):
        return np.split(w, np.cumsum([len(X) for X in self.x])[:-1])

    def choose(self, at, tolerance):
        """Take the atoms of an arrangement that say something new into the references. Returns how many of each element were there before."""
        before = [len(X) for X in self.x]
        for s, X in enumerate(self.x):
            new = at.x[at.kinds == s]
            if not len(new):
                continue
            K = (new @ new.T) ** POWER
            if len(X):
                half = solve_triangular(self.L[s], (X @ new.T) ** POWER, lower=True)
                K -= half.T @ half
            taken = []
            while len(X) + len(taken) < self.most:  # one at a time, always the newest
                n = int(np.argmax(np.diag(K)))
                if K[n, n] < tolerance:
                    break
                taken.append(n)
                K -= np.outer(K[:, n], K[n]) / K[n, n]
            self.x[s] = np.concatenate([X, new[taken]]) if len(X) else new[taken]
        self.L = [
            cholesky((X @ X.T) ** POWER + 1e-9 * np.eye(len(X)), lower=True) if len(X) else None
            for X in self.x
        ]
        return before

    def rows(self, at, start):
        """Energy, forces and stress that each reference from number `start` of its element on would give with weight one:
        [1 + 3 N + 6, reference], one array for each element."""
        space, N, out = self.space, len(at.kinds), []
        a = at.c.shape[1]
        slope = (at.dg[:, :, None, None] * at.Y[:, None, :, None]) * at.n[:, None, None, :] + at.g[
            :, :, None, None
        ] * at.dY[:, None]
        slope = slope.reshape(len(at.i), -1, 3)
        edges = np.searchsorted(at.group, np.arange(N * space.species + 1))
        for s, X in enumerate(self.x):
            X = X[start[s] :]
            M, own = len(X), np.flatnonzero(at.kinds == s)
            part = np.zeros((1 + 3 * N + 6, M))
            if M and len(own):
                u = at.x[own] @ X.T
                part[0] = (u**POWER).sum(axis=0)
                b, c = (
                    math.sqrt(1 - space.pairs) / space.scale[s, 1],
                    math.sqrt(space.pairs) / space.scale[s, 0],
                )
                three = X[:, a:].reshape(M, space.lmax + 1, a, a)
                self3 = at.x[own][:, a:].reshape(len(own), space.lmax + 1, a, a)
                A = np.zeros((len(own), M, a, len(space.angular.l)))
                A[..., 0] = c * (X[None, :, :a] - u[:, :, None] * at.x[own][:, None, :a])
                for l, w in enumerate(space.where):
                    y = at.c[own][:, :, w]
                    A[..., w] += (2 * b / math.sqrt(len(w))) * (
                        np.einsum('mab,ibk->imak', three[:, l], y, optimize=True)
                        - u[:, :, None, None] * (self3[:, l] @ y)[:, None]
                    )
                A *= (POWER * u ** (POWER - 1) / at.length[own][:, None])[:, :, None, None]
                A = A.reshape(len(own), M, space.species, -1)
                f = np.zeros((3, M))
                for n, i in enumerate(own):
                    for z in range(space.species):
                        p, q = edges[i * space.species + z], edges[i * space.species + z + 1]
                        if p == q:
                            continue
                        f = np.tensordot(A[n, :, z], slope[p:q], axes=(1, 1))  # [reference, pair, direction]
                        part[1 + 3 * i : 4 + 3 * i] += f.sum(axis=1).T
                        np.subtract.at(part, 1 + 3 * at.j[p:q, None] + np.arange(3), f.transpose(1, 2, 0))
                        virial = np.einsum('mpv,pw->vwm', f, at.d[p:q]) / at.volume
                        part[-6:] += virial[[0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]]
            out.append(part)
        return out

    def learn(self, atoms, energy, forces, stress=None, tolerance=1e-5, at=None):
        """Add one DFT calculation. stress: six numbers as ASE gives them (xx yy zz yz xz xy), eV/A^3."""
        at = at or self.look(atoms)
        before = self.choose(at, tolerance)
        for old in self.data:  # the new references seen from the arrangements learned before
            more = self.rows(self.look(old['atoms']), before)
            old['rows'] = [np.concatenate([a, b], axis=1) for a, b in zip(old['rows'], more)]
        target = np.concatenate([[energy], np.ravel(forces), np.zeros(6) if stress is None else stress])
        N, size = (
            len(atoms),
            self.slack * np.linalg.norm(forces, axis=1),
        )  # of the force on each atom, times slack
        weight = np.concatenate(
            [
                [1 / (self.energy_noise * N + 0.1 * size.sum())],
                np.repeat(1 / (self.noise + size), 3),
                np.full(6, 0 if stress is None else at.volume / (0.05 * N)),
            ]
        )
        self.data.append(
            {
                'atoms': atoms.copy(),
                'rows': self.rows(at, [0] * len(self.elements)),
                'target': target,
                'weight': weight,
            }
        )
        self.fit()

    def fit(self):
        self.offset = float(np.mean([d['target'][0] / len(d['atoms']) for d in self.data]))
        size = [len(X) for X in self.x]
        A, y = [], []
        for d in self.data:
            t = d['target'].copy()
            t[0] -= self.offset * len(d['atoms'])
            A.append(np.concatenate(d['rows'], axis=1) * d['weight'][:, None])
            y.append(t * d['weight'])
        # the prior: atomic energies that vary by about 1 eV over all surroundings
        prior = np.zeros((sum(size), sum(size)))
        n = 0
        for L, m in zip(self.L, size):
            if m:
                prior[n : n + m, n : n + m] = L.T
            n += m
        A, y = np.concatenate([*A, prior]), np.concatenate([*y, np.zeros(sum(size))])
        q, r = np.linalg.qr(A)
        self.weights = solve_triangular(r, q.T @ y)

    # ---- keeping it
    def save(self, path):
        meta = {
            'elements': self.elements,
            'cutoff': self.space.cutoff,
            'nmax': self.space.nmax,
            'lmax': self.space.lmax,
            'offset': self.offset,
        }
        np.savez_compressed(
            path,
            meta=json.dumps(meta),
            scale=self.space.scale,
            weights=self.weights,
            **{f'x{n}': X.astype('f4') for n, X in enumerate(self.x)},
        )

    @classmethod
    def load(cls, path):
        with np.load(path) as f:
            m = json.loads(str(f['meta']))
            out = cls(m['elements'], m['cutoff'], m['nmax'], m['lmax'])
            out.offset, out.space.scale, out.weights = m['offset'], f['scale'], f['weights']
            out.x = [f[f'x{n}'].astype(float) for n in range(len(out.elements))]
        out.x = [X / np.linalg.norm(X, axis=1)[:, None] if len(X) else X for X in out.x]
        out.L = [
            cholesky((X @ X.T) ** POWER + 1e-9 * np.eye(len(X)), lower=True) if len(X) else None
            for X in out.x
        ]
        return out


# ---------------------------------------------------------------- learning during a run
class OnTheFly(Calculator):
    """An ASE calculator that answers from the model where it can and from DFT where it must.

    ask(atoms) -> (energy, forces, stress or None) runs DFT. target: the error of the forces that is acceptable, as a part of their typical size,
    which counts as `floor` (eV/A) at least: a crystal starts at rest, where forces vanish.
    DFT is asked when an atom is more unfamiliar than `limit`, and after `pause` steps without a question. Each answer is compared with what the
    model would have said. If the model was right, limit and pause grow; if not, they shrink. Every comparison is kept in `log`."""

    implemented_properties = ('energy', 'forces', 'stress')

    def __init__(self, ask, model, target=0.1, floor=0.2, pause=10, longest=200, share=lambda *x: x, **kw):
        """share: hands the numbers of the first process to all others, for a run on several."""
        super().__init__(**kw)
        self.ask, self.model, self.target, self.share = ask, model, target, share
        self.floor, self.pause, self.longest = floor, pause, longest
        self.limit, self.since, self.steps = 0.02, 0, 0
        self.log = []  # [step, novelty, error of the forces, size of the forces]

    def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.steps += 1
        at, known = self.model.look(self.atoms), bool(self.model.data)
        new = self.share(float(self.model.novelty(at).max()))[0] if known else 1.0
        self.since += 1
        if known and new <= self.limit and self.since < self.pause:
            energy, forces, stress = self.share(*self.model.predict(at))
        else:
            energy, forces, stress = self.question(at, new, known)
        self.results = {'energy': energy, 'free_energy': energy, 'forces': forces}
        if stress is not None:
            self.results['stress'] = (
                stress.ravel()[[0, 4, 8, 5, 2, 1]] if np.shape(stress) == (3, 3) else np.asarray(stress)
            )

    def question(self, at, new, known):
        energy, forces, stress = self.ask(self.atoms)
        size = float(np.sqrt(np.mean(np.square(forces))))
        if known:
            guess = self.model.predict(at)[1]
            error = self.share(float(np.sqrt(np.mean((guess - forces) ** 2))))[0]
            self.log.append([self.steps, new, error, size])
            typical = np.sqrt(np.mean([row[3] ** 2 for row in self.log[-20:]]))
            good = error < self.target * max(typical, self.floor)
            if good:
                self.limit = max(self.limit, min(new, 0.3))
                self.pause = min(self.longest, 2 * self.pause) if self.since >= self.pause else self.pause
            else:
                self.limit = min(self.limit, max(0.7 * new, 1e-4))
                self.pause = max(5, self.pause // 2)
        self.since = 0
        self.model.learn(self.atoms, energy, forces, stress, at=at)
        return energy, forces, stress

    @property
    def calls(self):
        return len(self.model.data)
