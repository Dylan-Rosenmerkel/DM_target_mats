"""Filled states that make up whole levels.

A symmetry of the crystal that leaves a momentum where it is mixes the states of one energy with each other. If only some of them are filled, the level is cut
in two. Without exact exchange the material is then a metal, and its electrons are shared among the states. Exact exchange lowers the filled states against the
empty ones, so it opens a gap within the level, and a cycle that starts like this ends like this: with a gap and an energy that mean nothing. That happens
for semiconductors such as germanium, where the first cycle, with a simpler functional, fills a level that belongs above the gap."""

import numpy as np

SAME = 1e-4  # Hartree: states closer than this belong to one level
CUT = 1e-2  # the part (squared) of a filled state that a symmetry takes out of the space of the filled ones. For whole levels it is below 1e-7
REACH = 0.1  # Hartree (2.7 eV): only levels this close below the highest filled state may stay empty
MORE = 8  # empty states that are looked at


def pick(e, n):
    """The n states with the least sum of energies that make up whole levels: their numbers, or None if there are none. e: the energies, sorted. The highest
    level may go on above the last energy, so it is left out."""
    ends = [0, *(np.flatnonzero(np.diff(e) > SAME) + 1)]
    deep = max(x for x in ends if x == 0 or e[x - 1] < e[n - 1] - REACH)
    best = {deep: (0.0, ((0, deep),))}  # for every number of states: the least sum, and the levels
    for a, b in zip(ends, ends[1:]):
        if a < deep:
            continue
        more = {
            count + b - a: (total + e[a:b].sum(), (*levels, (a, b)))
            for count, (total, levels) in best.items()
            if count + b - a <= n
        }
        for count, found in more.items():
            if count not in best or found[0] < best[count][0]:
                best[count] = found
    return np.concatenate([np.arange(a, b) for a, b in best[n][1]]) if n in best else None


def cut(exchange, points, states):
    """The numbers of the momenta where the filled states of an insulator are not whole levels."""
    return [i for i, (p, x) in enumerate(zip(points, states)) if exchange.torn(p, x) > CUT]


def whole(exchange, r, lowest_empty):
    """The ground state r of an insulator with whole levels filled at every momentum, where that is possible. lowest_empty: scf.lowest_empty."""
    points, states, starts = r['points'], list(r['states']), list(r['starts'])
    for i in cut(exchange, points, states):
        p, x = points[i], states[i]
        n = x.shape[1]
        settings = {'V': r['V'], 'W': r['W'], 'U': r['U'], 'filled': n, 'n': MORE, 'tol': SAME / 10}
        e, y = lowest_empty(p, starts[i], None, **settings)
        found = pick(np.concatenate([r['bands'][i][:n], e]), n)
        if found is not None:
            every = np.hstack([x, y[:, :MORE]]).astype(p.kind)
            states[i] = every[:, found]
            starts[i] = np.hstack([every[:, found], np.delete(every, found, axis=1)])
    return {**r, 'states': states, 'starts': starts}
