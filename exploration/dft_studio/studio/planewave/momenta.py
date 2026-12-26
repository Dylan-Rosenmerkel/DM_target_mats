"""How a crystal answers to charges at every momentum: the loss function that a passing electron or a particle of dark matter meets.

    W(q + G, w) = -Im [eps(q, w)^-1](G, G),      eps(G, G') = 1 - v(G) chi0(G, G') v(G')  with  v(G) = (4 pi)^(1/2) / |q + G|

This is the random-phase approximation (RPA). chi0 is written down in dielectric.py. Light has no momentum to speak of and moves an electron at one k; here it goes from the filled state n at k to the empty
state m at k + q, both on the mesh. The reduced basis gives the states in one wedge of the zone. Everywhere else they are the same functions, turned as
the crystal is, u'(x) = u(R x + t), and with time running backwards also their complex conjugates.

    rho(G) = <n k| exp(-i(q + G)r) |m k + q>

is one Fourier component of a product of two functions. With few waves in the states, and wanted for a few hundred G, all of them together are one large
product of matrices, which is several times faster here than Fourier transforms."""

import math

import numpy as np

from .dielectric import FULL, SAME, TOGETHER, ends, filled_in, kernel, on_waves, symmetric, turns

LOST = 2e-3  # of a state may lie in short waves that are left out. With more, states of a compact d shell are no longer orthogonal
CLOSE = 1e-4  # Hartree: levels this close count as one, which the errors of the reduced basis have split
ROOM = 400_000  # numbers that fit into the memory next to the processor
BLOCK = 2000  # pairs of patterns that are taken from energies to frequencies together
FAINT = 2e-3  # screening by a pattern that is left out; the strongest ones of a semiconductor have several times one
PATTERNS = 400  # at most
ENOUGH = 10  # transitions for each wave, to find the patterns


def spinors(P):
    """What the turns P [n, 3, 3] (Cartesian, on columns) do to a spinor, [n, 2, 2]. A mirror counts as the turn that is left when space is turned inside out,
    which a spin does not notice. The sign is arbitrary."""
    P = P * np.sign(np.linalg.det(P))[:, None, None]
    out = np.empty((len(P), 2, 2), complex)
    for i, p in enumerate(P):
        # the products x_a x_b of the four numbers of a quaternion (w, x, y, z): a row of the largest one gives all of them safely
        d, trace = np.diag(p), np.trace(p)
        square = np.diag([1 + trace, *(1 + 2 * d - trace)])
        square[0, 1:] = square[1:, 0] = p[2, 1] - p[1, 2], p[0, 2] - p[2, 0], p[1, 0] - p[0, 1]
        for a, b in ((0, 1), (0, 2), (1, 2)):
            square[a + 1, b + 1] = square[b + 1, a + 1] = p[a, b] + p[b, a]
        j = int(np.argmax(np.diag(square)))
        w, x, y, z = square[j] / (2 * np.sqrt(square[j, j]))
        out[i] = [[w - 1j * z, -y - 1j * x], [y - 1j * x, w + 1j * z]]
    return out


class Momenta:
    """The states of a crystal on a whole mesh of momenta, and the loss function at the momenta of this mesh.

    basis: a Reduced with all bands that are wanted. filled: how many are filled, or for a metal Sea.filled. size: the mesh. energies: an ascending
    grid that starts at 0, as for Transitions. reach: the largest |q + G| (1/bohr). faint: see FAINT.
    drude: for a metal, the squares of the plasma frequencies of its free electrons. added: to the repulsion of the electrons, see
    local_kernel()."""

    def __init__(self, basis, filled, size, energies, reach, drude=None, added=None, each=map, faint=FAINT):
        self.basis, self.crystal, self.drude, self.each = basis, basis.crystal, drude, each
        self.size, self.energies = np.array(size), np.asarray(energies)
        self.reach, self.faint = reach, faint
        c = self.crystal
        self.more = added
        self.steps = np.stack(np.meshgrid(*[np.arange(n) for n in size], indexing='ij'), -1).reshape(-1, 3)
        x = self.steps / self.size
        self.k = x - np.floor(x + 0.5 - 1e-9)
        self.turns = turns(c)
        image = self._fold()
        self._solve(image, filled)
        edges = c.reciprocal / self.size[:, None]  # of one cell of the mesh
        self.across = np.linalg.cholesky(symmetric(c, edges.T @ edges))

    # ---- the states
    def _fold(self):
        """The momenta in the wedge that stand for all others. For each momentum of the mesh: which of them (home), the symmetry that leads back from
        there (turn), 1 or -1 where time runs backwards (sign), and the wave by which it is shifted."""
        image, there = self.basis.wedge(self.k, turns=True)
        self.shift = np.rint(image - np.einsum('ni,nij->nj', self.k, there)).astype(int)
        number = {tuple(R.ravel()): i for i, R in enumerate(self.crystal.rotations)}
        self.turn, self.sign = np.empty(len(self.k), int), np.ones(len(self.k), int)
        for i, back in enumerate(np.rint(np.linalg.inv(there)).astype(int)):
            if tuple(back.ravel()) not in number:
                self.sign[i], back = -1, -back
            self.turn[i] = number[tuple(back.ravel())]
        image, home = np.unique(np.round(image, 8), axis=0, return_inverse=True)
        self.home = home.ravel()
        return image

    def _long(self, some):
        """Numbers of the waves that hold all but LOST of every state, looked up at some momenta. For q -> 0 the strength of a transition is what is left
        of two orthogonal states, so every wave that is missing in them counts there more than anywhere else."""
        b = self.basis
        length = np.linalg.norm(b.G, axis=1)
        order = np.argsort(length, kind='stable')
        rest = np.zeros(len(order))
        for _, _, y, _ in b.states(some):
            x = np.abs(b.basis @ y) ** 2
            x = x.reshape(self.parts, len(order), -1).sum(axis=0)[order]
            rest = np.maximum(rest, (x[::-1].cumsum(axis=0)[::-1] / x.sum(axis=0)).max(axis=1))
        # rest[i]: what a state loses without the waves from number i on
        last = length[order[min(np.count_nonzero(rest > LOST), len(order) - 1)]]
        return np.flatnonzero(length <= last + 1e-9)

    def _solve(self, image, filled):
        """At every image: energies, those that belong to H, slopes, occupations, dH/dk between the states and their long waves."""
        b, c = self.basis, self.crystal
        self.parts, many = b.home.parts, len(b.m)
        near = self._long(image[:: max(1, len(image) // 4)])
        self.near = b.m[near]
        waves = b.basis[(many * np.arange(self.parts)[:, None] + near).ravel()]

        def some(k):
            found = []
            for E, e, y, push in b.states(k):
                p = np.array([y.conj().T @ x for x in push])
                v = np.einsum('dnn->nd', p).real
                x = (waves @ y).T.reshape(len(E), self.parts, -1)
                f = (np.arange(len(E)) < filled).astype(float) if isinstance(filled, int) else filled(E, v)
                found.append((E, e, v, f, p, x.astype(np.float32 if b.real else np.complex64)))
            return found

        parts = np.array_split(image, min(len(image), 64))
        found = [x for part in self.each(some, parts) for x in part]
        self.E, self.plain, self.v, self.f, self.p, self.x = (np.array(x) for x in zip(*found))
        self.low = int((self.f > FULL).sum(axis=1).max())  # bands that hold electrons somewhere
        self.high = int((self.f > 1 - FULL).sum(axis=1).min())  # bands that are full everywhere
        # the last level may be one of several with the same energy, and a part of them would answer differently in directions that are alike
        self.whole = self.E[:, -1:] - CLOSE > self.E
        # how fast one of several levels at the same energy climbs depends on how they are mixed; their average does not
        for E, v in zip(self.E, self.v):
            for some in np.split(np.arange(len(E)), np.flatnonzero(np.diff(E) > CLOSE) + 1):
                v[some] = v[some].mean(axis=0)
        phase = np.exp(2j * np.pi * c.shifts @ self.near.T)
        self.phase = (phase.real if b.real else phase).astype(self.x.dtype)
        self.spin = spinors(self.turns) if self.parts == 2 else None

    def states(self, i, bands):
        """The states at momentum number i, without exp(ikr): (their waves, [state, part, wave])."""
        turn, sign = self.turn[i], self.sign[i]
        x = self.x[self.home[i], bands] * self.phase[turn]
        if self.spin is not None:
            x = np.einsum('ab,nbg->nag', self.spin[turn], x).astype(np.complex64)
        if sign < 0:
            x = x.conj()
            if self.spin is not None:
                x = np.stack([x[:, 1], -x[:, 0]], axis=1)
        return sign * (self.near + self.shift[i]) @ self.crystal.rotations[turn], x

    # ---- transitions
    def _amplitudes(self, i, j, q, G):
        """rho(G) = sum_g u_n^*(g) u_m(g + G) for waves G, [m, n, wave], from the states n that hold electrons at momentum i to the states m with room at
        momentum j = i + q."""
        (at, low), (to, high) = self.states(i, slice(self.low)), self.states(j, slice(self.high, None))
        G = G + np.rint(self.k[i] + q - self.k[j]).astype(int)
        # the waves as single numbers, whose differences are those of the waves
        most = np.abs(at).max(axis=0) + np.abs(to).max(axis=0) + np.abs(G).max(axis=0) + 1
        sides = 2 * most + 1
        steps = np.array([sides[1] * sides[2], sides[2], 1])
        place = np.full(sides.prod(), len(at))
        place[(at + most) @ steps] = np.arange(len(at))
        which = place[((to + most) @ steps)[:, None] - G @ steps]  # [wave g + G, G]: the wave g, or nothing
        low = np.concatenate([low.conj(), np.zeros((*low.shape[:2], 1), low.dtype)], axis=2)
        low = np.ascontiguousarray(low.transpose(1, 2, 0))  # all states of one wave next to each other
        rho = np.zeros((len(high), len(G) * low.shape[2]), low.dtype)
        few = max(16, ROOM // rho.shape[1])
        for a in range(0, len(which), few):
            some = which[a : a + few]
            for left, right in zip(low, high.transpose(1, 0, 2)):
                rho += right[:, a : a + few] @ left.take(some, axis=0).reshape(len(some), -1)
        return rho.reshape(len(high), len(G), -1).transpose(0, 2, 1)

    def _transitions(self, some, to, q, G, still):
        """(energy, change within the cell of the mesh, amplitudes) of all transitions from the momenta `some` [(number, weight)], ready for the
        spectrum."""
        out = []
        for i, weight in some:
            j = to[i]
            a, b = self.home[i], self.home[j]
            gap = self.E[b, self.high :, None] - self.E[a, : self.low]  # [m, n]
            share = self.f[a, : self.low] - self.f[b, self.high :, None]
            climb = [
                self.sign[x] * self.v[self.home[x]] @ self.turns[self.turn[x]].T @ self.across for x in (i, j)
            ]
            wide = np.linalg.norm(climb[1][self.high :, None] - climb[0][: self.low], axis=-1)
            rho = self._amplitudes(i, j, q, G)
            use = (gap > SAME) & (share > FULL) & self.whole[b, self.high :, None]
            if still:  # q -> 0: the three directions of q first
                plain = self.plain[a, self.high :, None] - self.plain[a, : self.low]
                use &= plain > SAME
                p = np.einsum('ab,bnm->amn', self.turns[self.turn[i]], self.p[a][:, : self.low, self.high :])
                p = p if self.sign[i] > 0 else -p.conj()
                light = np.divide(p, plain, out=np.zeros(p.shape, p.dtype), where=plain > SAME)
                rho = np.concatenate([light.transpose(1, 2, 0), rho], axis=2)
            root = np.sqrt(gap[use] * share[use] * weight / len(self.k))
            out.append((gap[use], wide[use], (rho[use] * root[:, None]).astype(self.x.dtype)))
        return [np.concatenate(x) for x in zip(*out)]

    def _little(self, q):
        """The symmetries that leave the momentum q of the mesh where it is, apart from a wave G, [(number, 1 or -1 where time runs backwards)], and the
        momenta k that they leave of the mesh, [(number, how many it stands for)]."""
        label, seen, found = np.arange(len(self.k)), set(), []
        for i, R in enumerate(self.crystal.rotations):
            step = R * self.size / self.size[:, None]
            for sign in (1, -1):
                key = tuple((sign * R).ravel())
                shift = sign * q @ R - q
                if (
                    key in seen
                    or np.abs(shift - np.rint(shift)).max() > 1e-6
                    or np.abs(step - np.rint(step)).max() > 1e-6
                ):
                    continue
                seen.add(key)
                found.append((i, sign))
                image = sign * self.steps @ np.rint(step).astype(int) % self.size
                label = np.minimum(label, np.ravel_multi_index(tuple(image.T), self.size))
        return found, list(zip(*np.unique(label, return_counts=True)))

    def _turned(self, G, q, symmetries):
        """What the symmetries of _little() do to amplitudes: [(1 or -1 where time runs backwards, the turn, for each wave where it goes, its phase)], since
        rho(Q R) = exp(2 pi i Q t) rho(Q) for the turned states, and the complex conjugate at -Q R."""
        c, number, out = self.crystal, {tuple(g): i for i, g in enumerate(G)}, []
        for i, sign in symmetries:
            to = np.rint(sign * (G + q) @ c.rotations[i] - q).astype(int)
            phase = np.exp(2j * np.pi * G @ c.shifts[i])
            to = np.array([number[tuple(g)] for g in to])
            out.append((sign, sign * self.turns[i], to, phase if np.iscomplexobj(self.x) else phase.real))
        return out

    def _patterns(self, some, to, q, G, root, still, turned):
        """The patterns of charge that screen a steady field best, orthogonal, [wave, pattern]: the eigenvectors of the static response, all with more than
        `faint`. The response to any field lies almost entirely within them. They are found from some of the momenta."""
        many = len(self.k) / sum(weight for _, weight in some)
        gap, _, rho = self._gather(some, to, q, G, still)
        # transitions of high energy count a little more than for a steady field
        rho *= (
            np.sqrt(2 * many * self.crystal.holds / self.crystal.volume * (1 + gap)).astype(np.float32)[
                :, None
            ]
            / gap[:, None]
        )
        light, rho = rho[:, : 3 * still], rho[:, 3 * still :] * root
        A = rho.T @ rho.conj()
        if still:  # and what the long waves of light set in motion
            wing = rho.T @ light.conj()
            A += wing @ np.linalg.pinv(light.T @ light.conj()) @ wing.conj().T
        B = np.zeros(A.shape, complex if np.iscomplexobj(A) else float)
        for sign, _, place, phase in turned:
            z = A * phase[:, None] * phase.conj()
            B[place[:, None], place] += z if sign > 0 else z.conj()
        e, x = np.linalg.eigh(B / len(turned))
        e, x = e[::-1], x[:, ::-1]
        n = min(np.count_nonzero(e > self.faint), PATTERNS, len(e))
        while (
            0 < n < len(e) and e[n - 1] - e[n] < 1e-3 * e[n]
        ):  # all of those that symmetry makes alike, or none
            n -= 1
        return x[:, :n]

    def _gather(self, some, to, q, G, still):
        """All transitions from the momenta `some`, see _transitions()."""
        size = math.ceil(len(some) / 16)
        work = [some[i : i + size] for i in range(0, len(some), size)]
        found = self.each(lambda part: self._transitions(part, to, q, G, still), work)
        return [np.concatenate(x) for x in zip(*found)]

    def _symmetrise(self, S, alone, U, turned):
        """What the sum over all k gives, from the sum over those that _little() leaves."""
        still, acts = S.shape[1] - U.shape[1], []
        for sign, P, place, phase in turned:
            moved = np.zeros(U.shape, complex if np.iscomplexobj(S) else float)
            moved[place] = phase[:, None] * U
            D = np.eye(S.shape[1], dtype=S.dtype)
            D[:still, :still] = P[:still, :still]
            D[still:, still:] = U.conj().T @ (moved if sign > 0 else moved.conj())
            acts.append((sign, D, place))

        def one(e):
            x, y = np.zeros_like(S[e]), np.zeros_like(alone[e])
            for sign, D, place in acts:
                x += D @ (S[e] if sign > 0 else S[e].conj()) @ D.conj().T
                y[place] += alone[e]
            S[e], alone[e] = x / len(acts), y / len(acts)

        if len(acts) > 1:
            list(self.each(one, range(len(S))))

    def strengths(self, q):
        """Of all transitions with the momentum q (fractions, on the mesh): the waves G, sorted by |q + G|; the root of the repulsion for each; the patterns
        [wave, pattern]; the spectrum rho_a rho_b^* [energy, a, b] of the patterns, for q = 0 after the three directions; and |rho|^2 [energy, wave]."""
        c, q = self.crystal, np.asarray(q, float)
        still = not np.abs(q).max() > 1e-9
        far = np.ceil(self.reach * np.linalg.norm(c.cell, axis=1) / (2 * np.pi) + np.abs(q)).astype(int)
        G = np.stack(np.meshgrid(*[np.arange(-n, n + 1) for n in far], indexing='ij'), -1).reshape(-1, 3)
        length = np.linalg.norm((G + q) @ c.reciprocal, axis=1)
        use = np.flatnonzero((length <= self.reach) & (length > 1e-9))
        use = use[np.argsort(length[use], kind='stable')]
        G, root = G[use], (np.sqrt(4 * np.pi) / length[use]).astype(np.float32)
        step = np.rint(q * self.size).astype(int)
        to = np.ravel_multi_index(tuple(((self.steps + step) % self.size).T), self.size)
        symmetries, momenta = self._little(q)
        turned, pairs = self._turned(G, q, symmetries), self.low * (self.E.shape[1] - self.high)
        # ENOUGH transitions for each wave show the patterns
        few = max(1, len(momenta) // max(8, math.ceil(ENOUGH * len(G) / pairs)))
        U = self._patterns(momenta[few // 2 :: few], to, q, G, root, still, turned)
        size = 3 * still + U.shape[1]
        S = np.zeros((len(self.energies), size, size), self.x.dtype)
        alone = np.zeros((len(self.energies), len(G)), np.float32)
        onto = (root[:, None] * U.conj()).astype(S.dtype)

        def add(group):
            _, row, weight, share = group
            x, y = rho[row], alike[row]
            z = x.conj() * weight[:, None]
            return z.T @ x, (z * share[:, None]).T @ x, weight @ y, (weight * share) @ y

        many = max(1, TOGETHER // pairs)
        for start in range(0, len(momenta), many):
            gap, wide, rho = self._gather(momenta[start : start + many], to, q, G, still)
            alike = np.abs(rho[:, 3 * still :]) ** 2
            rho = np.concatenate([rho[:, : 3 * still], rho[:, 3 * still :] @ onto], axis=1)
            groups = ends(self.energies, gap, wide)
            for (i, *_), (whole, part, one, other) in zip(groups, self.each(add, groups)):
                S[i] += whole - part
                S[i + 1] += part
                alone[i] += one - other
                alone[i + 1] += other
        filled_in(self.energies, S)
        filled_in(self.energies, alone)
        factor = c.holds / c.volume
        S = np.conj(S, out=S) * factor
        alone *= factor * root**2
        self._symmetrise(S, alone, U, turned)
        return G, root, U, S, alone

    # ---- answers
    def _at_frequencies(self, S, turn):
        """turn @ S, [frequency, ...], a block at a time: S is far larger than the memory next to the processor."""
        flat = S.reshape(len(S), -1)
        out = np.empty((len(turn), flat.shape[1]), turn.dtype)

        def one(some):
            x = flat[:, some]
            out[:, some] = turn @ x if np.iscomplexobj(x) else turn.real @ x + 1j * (turn.imag @ x)

        list(self.each(one, [slice(a, a + BLOCK) for a in range(0, flat.shape[1], BLOCK)]))
        return out.reshape(len(turn), *S.shape[1:])

    def loss(self, q, w, eta, shift=0.0):
        """(q + G in 1/bohr [wave, 3], {theory: W [wave, frequency]}) for one momentum q of the mesh. eta: broadening; shift: of all empty bands
        (Hartree). For q = 0 the first momentum is q -> 0 itself. The answers then depend on the direction from which q comes; they are the averages
        over x, y and z."""
        G, root, U, S, alone = self.strengths(q)
        c, w, size = self.crystal, np.asarray(w), S.shape[1]
        still = size - U.shape[1]
        turn = kernel(w, eta, self.energies, shift).astype(np.complex64)
        chi0, alone = self._at_frequencies(S, turn), turn @ alone
        del S
        chi0[:, :still] *= np.sqrt(4 * np.pi)
        chi0[:, :, :still] *= np.sqrt(4 * np.pi)
        if still and self.drude is not None:
            chi0[:, :3, :3] += self.drude / (w * (w + 1j * eta))[:, None, None]
        # what acts on the electrons besides the outer field, in units of the repulsion: that itself, and what the theory adds to it
        ways = {'RPA': np.eye(size)}
        if self.more is not None:
            ways['ALDA'] = np.eye(size, dtype=complex)
            ways['ALDA'][still:, still:] += (
                U.conj().T / root @ on_waves(c, self.more, G) @ (U / root[:, None])
            )
        sets = [np.append(a, np.arange(still, size)) for a in range(still)] or [np.arange(size)]

        def one(j):
            out = np.zeros((len(ways), len(G) + bool(still)))
            for use in sets:
                chi = chi0[j][use[:, None], use].astype(complex)
                for x, act in zip(out, ways.values()):
                    # (1 - chi0 act)^-1 chi0 - chi0: what screening adds to the answer of the electrons one by one
                    more = np.linalg.solve(np.eye(len(chi)) - chi @ act[use[:, None], use], chi) - chi
                    if still:
                        x[0] -= (more[0, 0] + chi[0, 0]).imag
                        more = more[1:, 1:]
                    x[bool(still) :] -= (alone[j] + ((U @ more) * U.conj()).sum(axis=1)).imag
            return out / len(sets)

        found = np.array(list(self.each(one, range(len(w))))).transpose(1, 2, 0)
        vectors = (G + q) @ c.reciprocal
        if still:
            vectors = np.concatenate([np.zeros((1, 3)), vectors])
        return vectors, dict(zip(ways, found))
