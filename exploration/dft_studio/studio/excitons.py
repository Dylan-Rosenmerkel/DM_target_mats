"""Excitons: electron-hole pairs that hold on to each other, one by one.

From a Bethe-Salpeter run (engines/gpaw_excited.py, BSE): energy, binding, brightness, size and origin of the lowest pairs. And from two
masses and a dielectric constant alone: the hydrogen model in a crystal, and in a single layer the potential of Rytova and Keldysh, where the
attraction is hardly screened at large distance. Energies in eV, lengths in Angstrom, masses in electron masses."""

import math

import numpy as np

from . import structures as S
from .manybody import equivalent

COULOMB = 14.3996454  # e^2 / (4 pi eps0), eV A
KINETIC = 3.80998212  # hbar^2 / 2m, eV A^2
FEW = 4  # a pair on fewer k-points than this is larger than the grid can show
BRIGHT = 0.01  # a pair is bright with at least this part of the strength of the brightest in the list


# ---------------------------------------------------------------- pairs of a run
def radius(points, valleys, box):
    """Radius b (A) of a pair whose wave function falls off like exp(-r / b), from the number of k-points it is spread over.

    With p the share of each k-point, the sum of p^2 is one over that number. For exp(-r / b) it is 0.209 b^3 (in a layer 0.255 b^2) times the volume
    of one k-point; a pair that lives in several valleys counts them all. This needs no phases of the wave functions, which a run leaves arbitrary.
    box: the lengths (A) of the periodic directions of the cell times the numbers of k-points, as three (layer: two) vectors."""
    d = len(box)
    size = math.sqrt(np.linalg.det(box @ box.T))
    c = {3: 0.208975, 2: 4 / (5 * math.pi)}[d]
    return (valleys / points * size / ((2 * math.pi) ** d * c)) ** (1 / d)


def pairs(x, box):
    """The list of a run, ready to show: [{E, binding, count, f, bright, radius, seen, k, from, to}]. seen: the grid is fine enough for the radius,
    which is a lower limit otherwise."""
    top = max((sum(q['f']) for q in x['list']), default=0) or 1
    return [
        {
            'E': q['E'],
            'binding': x['edge'] - q['E'],
            'count': q['count'],
            'f': sum(q['f']) / len(q['f']),
            'bright': sum(q['f']) > BRIGHT * top,
            'radius': radius(q['points'], q['valleys'], box),
            'seen': q['points'] >= FEW * q['valleys'],
            **{key: q[key] for key in ('k', 'from', 'to')},
        }
        for q in x['list']
    ]


def namer(at):
    """A function that gives a momentum its usual letter (Γ, X, ...), or its fractions of the reciprocal cell."""
    special, same = at.cell.bandpath(npoints=0).special_points, equivalent(at)

    def name(k):
        k = np.array(k, float)
        letter = next((n for n, p in special.items() if same(k, np.array(p)) or same(-k, np.array(p))), None)
        return {None: 'k = ' + ' '.join(f'{v:.3g}' for v in k), 'G': 'Γ'}.get(letter, letter)

    return name


def _state(n, side):
    """'highest filled', 'second filled', ..., counted from the gap."""
    n = abs(n)
    first = {'filled': 'highest', 'empty': 'lowest'}[side]
    return f'{[first, "second", "third"][n] if n < 3 else f"{n + 1}th"} {side}'


def box_of(job, at):
    """The k-points repeat the cell: the vectors (A) of the box in which the pairs of a run live, without the empty direction of a layer."""
    flat = S.vacuum_axis(at)
    return np.array([n * v for i, (n, v) in enumerate(zip(job['params']['kpts'], at.cell[:])) if i != flat])


def _size(q):
    r = f'{q["radius"]:.2g}'
    return float(r) if q['seen'] else f'over {r}'


def sections(job, at, x, extra):
    from .analysis import item

    L = extra['excitons'] = pairs(x, box_of(job, at))
    below = [q for q in L if q['binding'] > 0]
    if not L:
        return []
    low, bright = L[0], next((q for q in L if q['bright']), None)
    name = namer(at)
    rows = [
        [
            round(q['E'], 3),
            round(q['binding'], 3),
            'Bright' if q['bright'] else 'Dark',
            q['count'],
            _size(q),
            f'{name(q["k"])}, {_state(q["from"], "filled")} to {_state(q["to"], "empty")} band',
        ]
        for q in below[:20]
    ]
    items = [
        item(
            'Lowest pair',
            round(low['E'], 3),
            'eV',
            ('Bright: light makes it directly' if low['bright'] else 'Dark: light alone cannot make it')
            + (f'. {low["count"]} of equal energy' if low['count'] > 1 else ''),
            'exciton',
        ),
        item(
            'Its binding energy',
            round(low['binding'], 3) if low['binding'] > 0 else None,
            'eV',
            'Below the smallest direct gap on this grid'
            if low['binding'] > 0
            else 'No pair is bound on this grid',
            'exciton',
        ),
    ]
    if bright is not low and bright:
        items.append(
            item(
                'Lowest bright pair', round(bright['E'], 3), 'eV', 'The first line that light sees', 'exciton'
            )
        )
    if low['binding'] > 0:
        items.append(
            item(
                'Its size',
                _size(low),
                'A',
                'Distance over which electron and hole find each other'
                if low['seen']
                else 'Larger than these k-points can show',
                'exciton',
            )
        )
    return [
        {
            'id': 'excitons',
            'title': 'Electron-hole pairs',
            'items': items,
            'note': 'An electron lifted out of the filled bands leaves a hole behind, and the two attract each other. A pair that is bound has less energy than the gap: light is absorbed there, below the gap, but no current flows until the pair is torn apart. Energies are counted for zero momentum of the pair.',
            'table': {
                'cols': [
                    'Energy (eV)',
                    'Binding (eV)',
                    'Light',
                    'Of equal energy',
                    'Size (Å)',
                    'Made mostly of',
                ],
                'rows': rows,
            }
            if rows
            else None,
        }
    ]


def trust(job, at, L, add):
    """The grid of k-points is a box for the pair: it must be larger than the pair."""
    if not L:
        return
    low = L[0]
    if low['binding'] <= 0:
        return
    box = min(np.linalg.norm(v) for v in box_of(job, at))
    room = box / low['radius']
    grid = f'{" × ".join(map(str, job["params"]["kpts"]))} k-points'
    if not low['seen']:
        add(
            'warn',
            'Room for the pair',
            f'{grid} give it a box of {box:.0f} Å, and the pair sits on hardly more than one of them: it is larger than this box, and its binding energy '
            'means little. Weakly bound pairs need more k-points than a run can afford. The estimate from masses is better for them: Tools, Excitons and dopants.',
        )
        return
    add(
        'ok' if room > 10 else 'warn',
        'Room for the pair',
        f'{grid} give it a box of {box:.0f} Å; its radius is about {low["radius"]:.2g} Å. '
        + (
            'That is enough.'
            if room > 10
            else 'In a box this tight the binding comes out too strong. Repeat with more k-points and watch where it settles.'
        ),
    )


# ---------------------------------------------------------------- from masses alone
def bound(mass, eps, thickness=0.0, flat=False):
    """(binding energy, radius) of the lowest pair of reduced mass `mass`. flat: in a layer of zero height with surroundings of dielectric constant
    `eps`, whose own response is the screening length `thickness` = 2 pi times the polarisability of the layer (Cudazzo et al. 2011)."""
    if not flat:
        return 13.605693 * mass / eps**2, 0.529177 * eps / mass
    from scipy.linalg import eigh_tridiagonal
    from scipy.special import struve, y0

    scale = 0.529177 * eps / mass / 2 + math.sqrt(0.529177 * thickness / mass)  # roughly the size of the pair
    n = 4000  # u = sqrt(r) R on an even grid of s = sqrt(r / scale), which puts most points near the middle
    s = (np.arange(n) + 0.5) * 7.0 / n
    h = s[1] - s[0]
    r = scale * s**2
    if thickness > 0:
        z = np.minimum(eps * r / thickness, 700.0)
        V = -COULOMB * math.pi / (2 * thickness) * (struve(0, z) - y0(z))
    else:
        V = -COULOMB / (eps * r)
    # -K / m (1/r) d/dr (r dR/dr) = (E - V) R with r = scale s^2: a symmetric problem with the weight s^3
    weight = 4 * scale**2 * s**3
    edge = np.arange(n + 1) * h  # the flux at the walls between the points
    k = KINETIC / mass / h**2
    diagonal = k * (edge[:-1] + edge[1:]) / weight + V
    off = -k * edge[1:-1] / np.sqrt(weight[:-1] * weight[1:])
    e, v = eigh_tridiagonal(diagonal, off, select='i', select_range=(0, 0))
    p = v[:, 0] ** 2
    return -float(e[0]), float((p * r).sum())


def estimate(me, mh, eps, plane=1.0, thick=0.0, around=1.0, layer=False):
    """What two masses and the screening give: {pair, donor, acceptor: {binding (eV), radius (A)}, screening (A)}.

    A layer is described by the crystal it comes from: dielectric constant in the plane and distance of the layers. Its screening length is
    thick (plane - 1) / 2; for MoS2 that is 45 A, against 41 A computed for the layer itself."""
    length = thick * (plane - 1) / 2 if layer else 0.0
    masses = {'pair': me * mh / (me + mh), 'donor': me, 'acceptor': mh}

    def level(m):
        E, r = bound(m, around if layer else eps, length, layer)
        return {'binding': E, 'radius': r}

    return {'screening': length, **{k: level(m) for k, m in masses.items() if k == 'pair' or not layer}}
