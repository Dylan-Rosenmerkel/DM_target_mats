"""How the centres of the Wannier functions move when a momentum across them changes, which tells a topological insulator from an ordinary one (Soluyanov and
Vanderbilt, Phys. Rev. B 83, 235401 (2011)). Used by the scripts for GPAW as well."""

import numpy as np

SMOOTH = 0.75  # smallest overlap of the states at neighbouring momenta: cos(41 degrees). Below it a line gets twice as many
DOUBLED = 3  # at most so many times
TOUCH = 1e-3  # eV: with a smaller gap no number of momenta makes the states change smoothly
CLOSE = 0.2  # a centre may come this close to the middle of the widest space, as a share of its width, before more lines are looked at
FAR = 0.3  # and centres may move this far from one line to the next
HALVED = 5  # rounds in which lines are added between two others


def places(links):
    """(centres, smallest overlap) of the filled states along a closed line of momenta. links: the overlaps <u(k)|u(k + step)> of neighbouring momenta, matrices
    between the filled states. The last one leads to the first momentum plus a reciprocal vector b, where the states are u(k) exp(-ib.r).

    An electron that sits at r has u(k) ~ exp(-ik.r), so each link holds exp(-i step.r), and all of them exp(-ib.r). The centres are fractions of the cell
    along the direction of the line, sorted. The overlap is 1 if the states hardly change from one momentum to the next."""
    W, least = np.eye(len(links[0])), 1.0
    for M in links:
        a, s, b = np.linalg.svd(M)
        W, least = W @ a @ b, min(least, s.min())
    return np.sort(-np.angle(np.linalg.eigvals(W)) / (2 * np.pi) % 1), float(least)


def widest(x):
    """Middle and width of the widest space between the centres x on the circle 0 ... 1."""
    d = np.diff(np.r_[x, x[0] + 1])
    return float((x[d.argmax()] + d.max() / 2) % 1), float(d.max())


def _room(a, b):
    """How close a centre in b comes to the middle of the widest space in a, as a share of its width."""
    middle, width = widest(a)
    return float(np.abs((b - middle + 0.5) % 1 - 0.5).min() / width)


def _move(a, b):
    """The longest way of a centre from a to b, as a share of the widest space in a. They keep their order on the circle."""
    ways = [np.abs((np.roll(b, i) - a + 0.5) % 1 - 0.5).max() for i in range(len(a))]
    return float(min(ways) / widest(a)[1])


def follow(centres, reciprocal, axis, value, spacing):
    """The centres on the plane k[axis] = value (fractions), from one side of half the plane to the other.

    centres(lines, along): for momenta lines [line, point, 3] that follow each other in the direction `along`, (the centres of each line, the smallest gap
    on it in eV, the smallest overlap). reciprocal: its vectors as rows. spacing: the first step along a line, in the same unit.
    The index `odd` is 1 if the middle of the widest space jumps over an odd number of centres.

    Where bands are inverted in a small part of the zone only, the states and the centres change fast there. So a line gets more momenta until neighbouring states
    are alike, and lines are added until the centres can be followed from each to the next."""
    long = np.linalg.norm(reciprocal, axis=1)
    along, across = sorted((i for i in range(3) if i != axis), key=lambda i: long[i])
    first = max(8, int(np.ceil(long[along] / spacing)))
    found = {}  # place of the line: its centres, smallest gap, smallest overlap, number of momenta

    def solve(todo):
        for n in (first * 2**i for i in range(DOUBLED + 1)):
            lines = np.zeros((len(todo), n, 3))
            lines[:, :, axis], lines[:, :, across], lines[:, :, along] = (
                value,
                todo[:, None],
                np.arange(n) / n,
            )
            for k, *line in zip(todo.tolist(), *centres(lines, along)):
                found[k] = *line, n
            todo = np.array([k for k in todo.tolist() if found[k][2] < SMOOTH and found[k][1] > TOUCH])
            if not len(todo):
                return

    solve(np.linspace(0, 0.5, 9))
    for turn in range(HALVED + 1):
        at = sorted(found)
        pairs = [(found[a][0], found[b][0]) for a, b in zip(at, at[1:])]
        room, move = [_room(*x) for x in pairs], [_move(*x) for x in pairs]
        between = [(a + b) / 2 for a, b, r, m in zip(at, at[1:], room, move) if r < CLOSE or m > FAR]
        if not between or turn == HALVED:
            break
        solve(np.array(between))
    jumps = 0
    for a, b in pairs:
        low, high = sorted((widest(a)[0], widest(b)[0]))
        jumps += int(((b > low) & (b < high)).sum())
    return {
        'axis': axis,
        'value': value,
        'along': along,
        'across': across,
        'k': at,
        'centres': [found[k][0].tolist() for k in at],
        'odd': jumps % 2,
        'gap': float(min(x[1] for x in found.values())),
        'overlap': float(min(x[2] for x in found.values())),
        'room': min(room),
        'move': max(move),
        'lines': max(x[3] for x in found.values()),
    }


def index(planes, layer):
    """The invariants [nu] of a layer or [nu0, nu1, nu2, nu3] of a crystal from the planes k3 = 0, k1 = 1/2, k2 = 1/2 and k3 = 1/2."""
    odd = [p['odd'] for p in planes]
    return odd if layer else [(odd[0] + odd[3]) % 2, *odd[1:]]


def planes_of(layer):
    """The planes [(axis, value)] that tell the class of a crystal, or of a layer with empty space in the direction `layer`."""
    return [(2, 0.0), (0, 0.5), (1, 0.5), (2, 0.5)] if layer is None else [(layer, 0.0)]
