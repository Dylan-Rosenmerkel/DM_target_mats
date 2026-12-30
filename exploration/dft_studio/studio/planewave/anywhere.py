"""The exact exchange between the functions of a reduced basis, at any momentum.

    <i|V(k)|j> = - sum_qsG v(k - q + G) P_i^*(G) P_j(G) ,    P_i(G) = the waves of w_qs^*(r) f_i(r)

has products P of a function f and a filled state w that do not depend on k. The momentum is only in v, so with v as a polynomial in k one pass over all
products is enough for all momenta:

    V(k) = sum_p x_p(k) M_p + Long(k) .

Three things make this fast and exact. The peak that v has at K = 0 without a screening is too sharp for a polynomial. It is taken out, and the few
products under it are kept (Long). The products are known from their values at a few hundred points (products.py). And for waves G that are far from zero
v is a polynomial in k - q with the same coefficients for all q, so that the sum over q can be done first."""

import math

import numpy as np

from .polynomials import powers, terms
from .products import GOAL, Grid, Products

SMOOTH = 0.15  # omega of what is taken out of v, as a part of the largest momentum. HSE06 has 0.18 in silicon
# what follows is in multiples of the largest momentum
SHELLS = ((2.5, 4), (6.0, 2))  # |G - q| from which on v is a polynomial in k of this degree
NEAR = 6.0  # |G| up to which each q has its own polynomials
OUTER = ((6.0, 5), (8.0, 4), (12.0, 3))  # |G| from which on v is a polynomial in k - q of this degree
ROWS, WAVES, MOMENTA = 64, 64, 8  # points, waves and momenta in one piece of work


def between(X, basis, m, k, radius, degree, weights, goal=GOAL):
    """(matrices M, Long or None) for the exchange.Exchange X and a basis of functions [spin and wave, function] with the plane waves m. x are the
    reduced.powers(k / radius) up to this degree. k: momenta to fit to (Cartesian), several more than there are terms. weights [function, mixture]:
    the mixtures of the functions that the products should be good for. goal: see Products."""
    mesh = Grid(X.grid, X.box, X.parts, half=False)
    functions = mesh.boxed(m, basis)
    found = Products(
        mesh, np.tensordot(weights.T.astype(functions.dtype), functions, 1), X.states, X.each, goal
    )
    at = np.concatenate([found.points + s * math.prod(mesh.size) for s in range(X.parts)])
    u = functions.reshape(len(functions), -1)[:, at]  # [function, spin and point]
    waves = [mesh.boxed(*x).reshape(x[1].shape[1], -1)[:, at] for x in X.states]
    size = np.linalg.norm(X.G @ X.crystal.reciprocal, axis=1)
    near = np.flatnonzero(size < NEAR * radius)
    M, long = _near(X, found.z[near], X.G[near], u, waves, k, radius, degree)
    ends = [*(x * radius for x, _ in OUTER), np.inf]
    shells = [
        (np.flatnonzero((size >= a) & (size < min(b, X.top))), d)
        for a, b, (_, d) in zip(ends, ends[1:], OUTER)
    ]
    shells = [(here, d) for here, d in shells if len(here)]
    if shells:
        M = M + _far(X, found.z, shells, u, waves, k, radius, degree)
    M = (M + M.conj().transpose(0, 2, 1)) / 2
    return M.real if X.crystal.real_matrix else M, long


def _near(X, z, G, u, waves, k, radius, degree):
    """The part of the waves G close to zero, with one polynomial for each momentum q and each wave. z: the interpolating functions of the products for
    these waves. u, waves: the functions and the filled states at the points."""
    c, count, reals = X.crystal, len(u), X.crystal.real_matrix
    degrees = [degree, *(d for _, d in SHELLS)]
    ends = [0.0, *(x * radius for x, _ in SHELLS), np.inf]
    some = [k[: 2 * len(terms(d)) + 10] for d in degrees]
    fits = [np.linalg.pinv(powers(x / radius, d)[0], rcond=1e-12) for x, d in zip(some, degrees)]
    places = [_places(degree, d) for d in degrees]
    smooth, peak = X.coulomb.split(SMOOTH * radius)
    wide = 7 * SMOOTH * radius + X.coulomb.radius  # there the peak has come down to exp(-12)
    kind = np.dtype(np.float32 if reals else np.complex64)

    def part(q, w):
        K = (G - q) @ c.reciprocal
        size = np.linalg.norm(K, axis=1)
        values = (w.conj()[:, None] * u).reshape(len(w), count, X.parts, -1).sum(axis=2)
        P = np.tensordot(values, z, (2, 1)).transpose(2, 1, 0)  # [wave, function, state]
        if reals:
            P = np.concatenate([P.real, P.imag], axis=2)
        out = np.zeros((len(terms(degree)), count * count), kind)
        for a, b, x, fit, to in zip(ends, ends[1:], some, fits, places):
            here = np.flatnonzero((size >= a) & (size < min(b, X.top)))
            for one in (here[i : i + WAVES] for i in range(0, len(here), WAVES)):
                v = (fit @ smooth(K[one] + x[:, None])).astype(np.float32)
                now = np.ascontiguousarray(P[one])
                now = (now.conj() @ now.transpose(0, 2, 1)).reshape(len(one), -1)
                out[to] -= (v @ now.view(np.float32)).view(kind)
        if not peak:
            return out, None
        under = np.flatnonzero(size < wide + radius)
        under = under[(np.linalg.norm(K[under][:, None] + k, axis=2) < wide).any(axis=1)]
        return out, (K[under], P[under].transpose(0, 2, 1))

    total, products = 0, []
    for x, under in X.each(part, X.q, waves):
        total = total + x.astype(float if reals else complex)
        products.append(under)
    total = total.reshape(-1, count, count) / (c.volume * len(X.q))
    if not peak:
        return total, None
    most = max(P.shape[1] for _, P in products)  # filled states; in a metal some momenta have fewer
    P = np.concatenate([np.pad(P, ((0, 0), (0, most - P.shape[1]), (0, 0))) for _, P in products])
    P = P / np.sqrt(c.volume * len(X.q))
    return total, Long(peak, wide, np.concatenate([K for K, _ in products]), P)


def _far(X, z, shells, u, waves, k, radius, degree):
    """The part of the waves far from zero. There v(k - q + G) is a polynomial in k - q, the same for all q:

        V_ij(k) = - sum_t sum_q (k - q)^t  u_i^+ (W_t D_q) u_j ,   W_t(p, p') = sum_G z_p^*(G) v_t(G) z_p'(G) ,   D_q(p, p') = sum_s w_s(p) w_s^*(p')

    with an element by element product of W and D. shells: [(numbers of waves, degree)]."""
    c, parts, count, points = X.crystal, X.parts, len(u), z.shape[1]
    q = np.array(X.q) @ c.reciprocal
    random = np.random.default_rng(4)
    most = max(d for _, d in shells)
    order, fitted = terms(most), []
    for here, d in shells:
        n = 6 * len(terms(d))
        apart = k[random.integers(len(k), size=n)] - q[random.integers(len(q), size=n)]
        fit = np.linalg.pinv(powers(apart / radius, d)[0], rcond=1e-12)
        K = X.G[here] @ c.reciprocal
        v = np.concatenate([X.coulomb(K + x[:, None]) for x in np.array_split(apart, 8)])
        fitted.append((z[here], _places(most, d), (fit @ v).astype(np.float32)))
    moments = powers(-q / radius, most)[0].astype(np.float32)
    # (k - q)^t = sum_b (t over b) (-q)^b k^(t - b)
    where = {x: i for i, x in enumerate(order)}
    ways = [
        [
            (where[b], where[tuple(x - y for x, y in zip(t, b))], math.prod(map(math.comb, t, b)))
            for b in order
            if all(y <= x for x, y in zip(t, b))
        ]
        for t in order
    ]

    def part(rows):
        """Some rows of the matrices, and all columns that are not to the left of them. That is enough, because the matrices are Hermitian."""
        first, r = rows[0], len(rows)
        mine = np.concatenate([rows + s * points for s in range(parts)])
        columns = np.concatenate([np.arange(first, points) + s * points for s in range(parts)])
        D = np.zeros((len(order), len(mine) * len(columns)), np.complex64)  # sum_q (-q)^b D_q
        for start in range(0, len(waves), MOMENTA):
            some = waves[start : start + MOMENTA]
            one = np.array([(w[:, mine].T @ w[:, columns].conj()).ravel() for w in some])
            D += (moments[start : start + MOMENTA].T @ one.view(np.float32)).view(np.complex64)
        D = D.reshape(-1, parts, r, parts, points - first)
        W = np.zeros((len(order), r, points - first), np.complex64)
        for x, places, v in fitted:
            left, right = x[:, rows].conj().T, x[:, first:]
            for i, y in zip(places, v):
                W[i] += (left * y) @ right
        W[:, :, :r] /= 2  # the block on the diagonal is there twice
        M = np.zeros_like(D)
        for x, way in zip(W, ways):
            for b, a, times in way:
                M[a] += times * x[None, :, None] * D[b]
        M = M.reshape(len(order), len(mine), len(columns))
        return np.array([(u[:, mine].conj() @ x) @ u[:, columns].T for x in M])

    out = np.zeros((len(terms(degree)), count, count), complex)
    to = _places(degree, most)
    for x in X.each(part, np.array_split(np.arange(points), points // ROWS + 1)):
        out[to] -= x + x.conj().transpose(0, 2, 1)
    return out / (c.volume * len(q))


class Long:
    """The part of the exchange that comes from the peak of v at K = 0, in a basis of functions: - sum v(k + K) P^+ P. K: q and G together, [n, 3].
    P: products of the filled states and the functions [n, state, function]."""

    def __init__(self, v, reach, K, P):
        self.v, self.reach, self.K, self.P = v, reach, K, P.astype(complex if np.iscomplexobj(P) else float)

    def _near(self, k):
        K = self.K + k
        use = (K**2).sum(axis=1) < self.reach**2
        return K[use], self.P[use]

    def matrix(self, k):
        """[function, function] at the momentum k (Cartesian)."""
        K, P = self._near(k)
        P = (P * np.sqrt(np.maximum(self.v(K), 0))[:, None, None]).reshape(-1, P.shape[2])
        return -P.conj().T @ P

    def slopes(self, k, y):
        """dV/dk y [direction, function, state] for states y [function, state] in the basis."""
        K, P = self._near(k)
        a = P @ y
        left = P.reshape(-1, P.shape[2]).conj().T
        size = left.shape[1], y.shape[1]  # either may be 0
        return np.array([-left @ (a * v[:, None, None]).reshape(size) for v in self.v.slopes(K)[1].T])


def _places(degree, low):
    """Where the terms of powers(., low) stand in powers(., degree)."""
    where = {x: i for i, x in enumerate(terms(degree))}
    return [where[x] for x in terms(low)]
