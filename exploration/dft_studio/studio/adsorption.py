"""What lands on a surface: where an atom or a molecule sits, how firmly it holds, and what it does to the surface.

The adsorption energy compares three calculations,

    E = E(surface with the guest) - E(clean surface) - E(free guest),

and is negative when the guest sticks. The guest starts from every kind of place that the surface offers: on top of an atom, on the bridge between two,
in the hollow between three or more. The atoms then move to rest, those in the lower half of a slab excepted, which stand for the crystal below.

Gases such as hydrogen and oxygen consist of pairs. For their atoms the energy against half a pair is given too; it tells whether the surface can split
the gas."""

import itertools
import math

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, covalent_radii, ground_state_magnetic_moments

from . import methods as M
from . import stm
from . import structures as S
from .items import item
from .kinds import MAGNETIC, unpaired_electrons
from .planewave.bonds import NONMETAL
from .symmetries import spglib

APART, THICK = 5.0, 8.0  # Angstrom: between copies of the guest; the slab
BELOW, ABOVE = 5.0, 9.0  # Angstrom of empty space below the slab and above the guest
MOST, ATOMS = 6, 200  # places in one run; atoms in the cell
LEAST = 0.8  # Angstrom above the outermost atoms, where a guest starts that is not on top of an atom
OUTER = 0.8  # atoms this much below the highest one still belong to the outermost layer
BOLTZMANN = 8.617333262e-5  # eV/K
TRIES = 1e13  # 1/s, how often a guest shakes at its place
FIRST = (  # what the menu offers before the rest of the library
    ('atom:H', 'Hydrogen atom'),
    ('atom:O', 'Oxygen atom'),
    ('atom:N', 'Nitrogen atom'),
    ('atom:Li', 'Lithium atom'),
    ('mol-g2-h2', 'Hydrogen, H2'),
    ('mol-g2-o2', 'Oxygen, O2'),
    ('mol-g2-n2', 'Nitrogen, N2'),
    ('mol-g2-co', 'Carbon monoxide, CO'),
    ('mol-g2-no', 'Nitric oxide, NO'),
    ('mol-g2-h2o', 'Water, H2O'),
    ('mol-g2-oh', 'Hydroxyl, OH'),
    ('mol-g2-co2', 'Carbon dioxide, CO2'),
    ('mol-g2-nh3', 'Ammonia, NH3'),
    ('mol-g2-ch4', 'Methane, CH4'),
    ('mol-g2-c2h4', 'Ethylene, C2H4'),
    ('mol-g2-c6h6', 'Benzene, C6H6'),
)


# ---------------------------------------------------------------- the guest
def guest(name):
    """An atom ('atom:H') or a molecule of the library -> Atoms around the origin, unpaired electrons."""
    if name.startswith('atom:'):
        e = name[5:]
        if e not in atomic_numbers or not e or atomic_numbers[e] > 103:
            raise ValueError(f'"{e}" is not an element.')
        return Atoms(e), int(round(ground_state_magnetic_moments[atomic_numbers[e]]))
    from . import library

    m = library.get(name)
    at = S.from_dict(m)
    at = Atoms(at.symbols, positions=at.positions - at.positions.mean(axis=0))
    return at, unpaired_electrons(at, 'molecule', m.get('unpaired')) or 0


def poses(at):
    """The ways a molecule can meet a surface: [(name, what it means)], the most likely one first. [] for a single atom."""
    if len(at) == 1:
        return []
    r = at.positions - at.positions.mean(axis=0)
    size = np.linalg.norm(r, axis=1)
    flat = [('flat', 'Lying flat')] if len(at) == 2 or np.linalg.svd(r)[1][-1] < 0.1 else []
    ends = []
    for e in sorted(set(at.symbols), key=lambda e: ('CNOSPF'.find(e) % 9, e)):
        far = max(size[i] for i, s in enumerate(at.symbols) if s == e)
        if far > 0.05:
            z = turned(at, f'{e} down').positions[:, 2]
            # What lies below the middle of the molecule is really this atom
            if at.symbols[int(z.argmin())] == e:
                ends.append((f'{e} down', f'{e} towards the surface'))
            elif len(at) > 3 and at.symbols.count(e) == 1:
                ends.append((f'{e} down', f'The side of {e} towards the surface'))
    # Methane and its like: three hydrogen atoms below, one above
    if len(set(at.symbols)) == 2 and len(at) > 4 and not flat:
        ends.append(('up', 'One tip up'))
    # a molecule that has an end of its own, as CO, ammonia and water have, holds on with it; the others lie down if they can
    alone = [
        e for e in set(at.symbols) if at.symbols.count(e) == 1 and any(q[0] == f'{e} down' for q in ends)
    ]
    return ends + flat if alone and len(at) < 5 or not flat else flat + ends


def poses_end(at):
    """The element at the tips of a molecule: the one that lies farthest from its middle."""
    r = at.positions - at.positions.mean(axis=0)
    return at.symbols[int(np.linalg.norm(r, axis=1).argmax())]


def turned(at, pose, turn=0.0):
    """The molecule in one of its poses(), turned about the upright by `turn` degrees. Its middle is at the origin."""
    r = at.positions - at.positions.mean(axis=0)
    if len(at) > 1:
        if pose == 'flat':
            axes = np.linalg.svd(r)[2]  # longest first
            r = r @ (axes if np.linalg.det(axes) > 0 else axes * [[1], [1], [-1]]).T
        elif pose == 'up':
            r = turned(at, poses_end(at) + ' down').positions * [1, -1, -1]
        else:
            e = pose.split()[0]
            mine = [i for i, s in enumerate(at.symbols) if s == e]
            if not mine:
                raise ValueError(f'The molecule holds no {e}.')
            down = r[max(mine, key=lambda i: np.linalg.norm(r[i]))]
            if np.linalg.norm(down) < 1e-3:
                raise ValueError(f'{e} sits in the middle of the molecule and cannot point down.')
            down = down / np.linalg.norm(down)
            side = np.cross(down, np.eye(3)[np.argmin(abs(down))])
            side /= np.linalg.norm(side)
            r = r @ np.array([side, np.cross(-down, side), -down]).T
    c, s = math.cos(math.radians(turn)), math.sin(math.radians(turn))
    return Atoms(at.symbols, positions=r @ np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]]))


# ---------------------------------------------------------------- the places
def _delaunay(points, cell):
    """Triangles between points of a plane that repeat with `cell`: centres, radii, and the corners of each as rows (point, repetition)."""
    from scipy.spatial import Delaunay

    shifts = np.array(list(itertools.product(range(-2, 3), repeat=2)))
    many = np.concatenate([points + n @ cell for n in shifts])
    owner = [(i, tuple(n)) for n in shifts for i in range(len(points))]
    inside = np.linalg.inv(cell)
    out = []
    for t in Delaunay(many).simplices:
        a, b, c = many[t]
        m = 2 * np.array([b - a, c - a])
        if abs(np.linalg.det(m)) < 1e-3:
            continue
        centre = np.linalg.solve(m, [b @ b - a @ a, c @ c - a @ a])
        f = centre @ inside
        if np.all((f > -0.5 - 1e-6) & (f < 1.5 + 1e-6)):
            out.append((centre, float(np.linalg.norm(centre - a)), [owner[i] for i in t]))
    return out


def places(slab):
    """Every different place on the upper side of a slab: [{'name', 'what', 'xy' (fractions), 'kind'}], places on top first.

    Corners, edges and middles of the triangles between the outermost atoms (Delaunay). Where more than three atoms lie on one circle, as in a square or
    a honeycomb, their triangles have the same middle and make one hollow. Atoms further down that can be seen from above are places on top as well."""
    cell, pos = slab.cell[:2, :2], slab.positions
    z, radius = pos[:, 2], covalent_radii[slab.numbers]
    outer = np.flatnonzero(z > z.max() - OUTER)
    flat, names = pos[outer, :2], [slab.symbols[int(i)] for i in outer]

    inside = np.linalg.inv(cell)

    def apart(p, q):
        return between(p @ inside, q @ inside, cell)

    bonds = np.bincount(S.bonded(slab)[0], minlength=len(slab))
    found = []

    def add(kind, xy, name, what):
        if all(apart(xy, x['at']) > 0.35 for x in found):
            found.append({'kind': kind, 'at': np.array(xy, float), 'name': name, 'what': what})

    for i, p, e in zip(outer, flat, names):
        add('top', p, f'On top of {e}', f'above {e} with {bonds[i]} neighbours, in the outermost layer')

    def beneath():
        """Atoms further down that nothing covers."""
        for i in np.argsort(-z):
            e, lower = slab.symbols[int(i)], z.max() - z[i]
            if (
                lower + 1e-9 > OUTER
                and lower < 2.6
                and all(
                    apart(pos[i, :2], pos[j, :2]) > 0.55 * (radius[i] + radius[j])
                    for j in np.flatnonzero(z > z[i] + 0.3)
                )
            ):
                name = f'On top of {e}' + (', deeper' if e in names else '')
                add(
                    'top',
                    pos[i, :2],
                    name,
                    f'above {e} with {bonds[i]} neighbours, {lower:.1f} Å below the outermost atoms',
                )

    single = len(set(slab.symbols)) == 1
    if not single:
        beneath()
    hollows = []
    for centre, r, corners in _delaunay(flat, cell):
        for x in hollows:
            if np.linalg.norm(x['at'] - centre) < 0.1:
                x['corners'] |= set(corners)
                break
        else:
            hollows.append({'at': centre, 'r': r, 'corners': set(corners)})
    bridges = {}
    for x in hollows:
        corners = sorted(x['corners'])
        ring = np.array([flat[i] + np.array(n) @ cell for i, n in corners])
        turn = np.argsort(np.arctan2(*(ring - x['at']).T[::-1]))
        corners = [corners[k] for k in turn]
        x['ring'] = [names[i] for i, _ in corners]
        for (i, n), (j, m) in zip(corners, corners[1:] + corners[:1]):
            a, b = flat[i] + np.array(n) @ cell, flat[j] + np.array(m) @ cell
            bridges[tuple(np.round((a + b) / 2, 3))] = (
                np.linalg.norm(a - b),
                names[i],
                names[j],
                (a + b) / 2,
            )
        sides = np.linalg.norm(ring[turn] - np.roll(ring[turn], 1, axis=0), axis=1)
        x['close'] = len(ring) == 3 and np.ptp(sides) < 0.03 * sides.max()
        # the circle around a flat triangle has its middle outside: take the middle of the corners then
        x['place'] = x['at'] if _inside(ring[turn], x['at']) else ring.mean(axis=0)
    short = min((d for d, *_ in bridges.values()), default=0)
    for d, a, b, xy in sorted(bridges.values(), key=lambda q: q[:3]):
        if d < min(1.6 * short, 4.6):
            a, b = sorted((a, b))
            add(
                'bridge',
                xy,
                f'Bridge {a}\u2013{b}',
                f'between {f"two {a}" if a == b else f"{a} and {b}"} that lie {d:.1f} Å apart',
            )
    second = np.sort(z.max() - z[z <= z.max() - OUTER])  # how deep the atoms below the outermost layer lie
    for x in sorted(hollows, key=lambda q: q['r']):
        if x['r'] > 4.0:
            continue
        below = [
            (z.max() - z[i], slab.symbols[int(i)])
            for i in range(len(slab))
            if z[i] <= z.max() - OUTER and apart(pos[i, :2], x['place']) < 0.4
        ]
        ring, name, what = x['ring'], 'Hollow', f'between {_counted(x["ring"])}'
        if below:
            depth, e = min(below)
            what += f', above {e} {depth:.1f} Å further down'
        if single and x['close'] and len(second):  # the names used for close-packed metals
            name = 'Hollow (hcp)' if below and depth < second[0] + 0.3 else 'Hollow (fcc)'
        add('hollow', x['place'], name, what)
    if single:
        beneath()
    out = _different(slab, found)
    for n in {x['name'] for x in out}:
        same = [x for x in out if x['name'] == n]
        for k, x in enumerate(same[1:], 2):
            x['name'] = f'{n} ({k})'
    return out


def _inside(ring, p):
    side = [np.linalg.det([b - a, p - a]) for a, b in zip(ring, np.roll(ring, -1, axis=0))]
    return min(side) > -1e-3 or max(side) < 1e-3


def _counted(L):
    return ' and '.join(f'{L.count(e)} {e}' for e in sorted(set(L)))


def turns(slab):
    """The symmetries that keep the upper side of a slab up: (2 x 2 integers, shift), for fractions of its cell."""
    out = [(np.eye(2), np.zeros(2))]
    cell = (slab.cell[:], slab.get_scaled_positions(), slab.numbers)
    d = spglib.get_symmetry(cell, symprec=1e-2) if spglib else None
    for R, t in zip(d['rotations'], d['translations']) if d is not None else ():
        upright = R[2, 2] == 1 and not (R[2, :2].any() or R[:2, 2].any())
        if upright and abs(t[2] - round(t[2])) * slab.cell[2, 2] < 0.05:
            out.append((R[:2, :2], t[:2]))
    return out


def smallest(at):
    """A layer in its smallest cell, with the same side up. (The standard cell of structures.primitive() may turn it over.)"""
    if spglib is None or at.get_initial_magnetic_moments().any():
        return at
    r = spglib.standardize_cell(
        (at.cell[:], at.get_scaled_positions(), at.numbers), to_primitive=True, no_idealize=True, symprec=1e-3
    )
    if r is None or len(r[2]) >= len(at):
        return at
    cell = r[0]
    up = int(np.argmax(np.abs(cell[:, 2])))
    flat = [i for i in range(3) if i != up]
    if np.abs(cell[flat, 2]).max() > 1e-3 or np.abs(cell[up, :2]).max() > 1e-3:
        return at
    out = Atoms(r[2], positions=r[1] @ cell, pbc=True)
    a, b, c = cell[flat[0]], cell[flat[1]], cell[up] * np.sign(cell[up, 2])
    out.set_cell([a, b, c] if a[0] * b[1] > a[1] * b[0] else [b, a, c])
    out.rotate(-math.degrees(math.atan2(*out.cell[0, 1::-1])), 'z', rotate_cell=True)
    out.wrap()
    return out


def between(f, g, cell):
    """The distance of two places of a repeating plane, A."""
    d = np.asarray(f) - g
    d = d - np.round(d)
    return min(np.linalg.norm((d + n) @ cell) for n in itertools.product((-1, 0, 1), repeat=2))


def _different(slab, found):
    """One of each set of places that the symmetries of the slab turn into each other, with fractions 'xy' between 0 and 1."""
    ways, cell, out = turns(slab), slab.cell[:2, :2], []
    for x in found:
        f = x.pop('at') @ np.linalg.inv(cell)
        if not any(between(R @ f + t, y['xy'], cell) < 0.1 for R, t in ways for y in out):
            out.append(dict(x, xy=[round(float(v) % 1, 6) % 1 for v in f]))
    return out


# ---------------------------------------------------------------- the cell
def repeats(cell, apart):
    """The smallest number of surface cells (n, m) in which copies of the guest are at least `apart` A from each other."""

    def shortest(n, m):
        a, b = n * cell[0], m * cell[1]
        return min(
            np.linalg.norm(i * a + j * b) for i, j in itertools.product(range(-2, 3), repeat=2) if i or j
        )

    L = [
        (n * m, abs(n - m), n, m) for n in range(1, 13) for m in range(1, 13) if shortest(n, m) > apart - 0.05
    ]
    if not L:
        raise ValueError(f'Copies that lie {apart:g} Å apart need too large a cell.')
    return min(L)[2:]


def reach(a, b, how):
    """How far atom a of a guest starts from atom b of the surface, A. how: 'bond', at the length of a bond; 'touch', where two closed shells touch;
    'near', for a whole molecule on open bonds: its atoms, hydrogen excepted, bind to metal atoms and stay a little apart from everything else."""
    from .tools import vdw

    if how == 'bond' or how == 'near' and a != 'H' and b not in NONMETAL:
        return 1.05 * (covalent_radii[atomic_numbers[a]] + covalent_radii[atomic_numbers[b]])
    return float(sum(vdw([a, b]))) * (0.85 if how == 'near' else 1)


def start(at, unpaired, slab):
    """How a guest meets this slab at first, for reach(). Whole molecules only touch a single layer, or a stack of them."""
    if len(at) == 1 or unpaired:
        return 'bond'
    return 'touch' if np.ptp(slab.positions[:, 2]) < 4.5 or len(S.bonded_units(slab)) > 1 else 'near'


def lay(slab, at, xy, how, on_atom=False):
    """Positions of the guest above the place xy (fractions of the slab's cell): as low as the distances to all atoms of the surface allow.
    Between atoms it stays above the outermost ones; in a wide opening it would start inside the crystal otherwise."""
    r = at.positions.copy()
    r[:, :2] += np.asarray(xy) @ slab.cell[:2, :2]
    low = int(np.argmin(at.positions[:, 2]))
    # One end points down: that one goes to the place, not the middle of the molecule
    if np.ptp(at.positions[:, 2]) > 0.3:
        r[:, :2] -= at.positions[low, :2]
    height = -math.inf
    for n in itertools.product((-1, 0, 1), repeat=2):
        for e, p in zip(slab.symbols, slab.positions + np.array(n) @ slab.cell[:2]):
            for g, q in zip(at.symbols, r):
                d2 = reach(g, e, how) ** 2 - ((q - p)[:2] ** 2).sum()
                if d2 > 0:
                    height = max(height, p[2] + math.sqrt(d2) - q[2])
    if not on_atom:
        height = max(height, slab.positions[:, 2].max() + LEAST - r[low, 2])
    r[:, 2] += height
    return r


def build(surface, name, pose=None, turn=0.0, apart=APART, chosen=None, how=None, hold=False):
    """The run for a guest on a slab or a layer. surface: from builders.surface() or a single layer, smallest cell, empty space along the third edge.
    chosen: names of places, None for the first MOST. hold: the lower half stands for a crystal and stays where it is.
    -> structure with the guest at the first place, extra, all places."""
    if not stm.upright(surface.cell[:]):
        raise ValueError(
            'The empty space must lie along the third edge of the cell, and that edge must stand upright on the surface.'
        )
    at, unpaired = guest(name)
    ways = poses(at)
    pose = pose if pose in [w[0] for w in ways] else (ways[0][0] if ways else '')
    at = turned(at, pose, float(turn or 0))
    small = stm.middle(surface)
    sites = places(small)
    n = repeats(small.cell[:], max(float(apart or APART), 1.5 + np.ptp(at.positions[:, :2], axis=0).max()))
    if len(small) * n[0] * n[1] + len(at) > ATOMS:
        raise ValueError(
            f'The cell would hold {len(small) * n[0] * n[1] + len(at)} atoms. Bring the copies closer together, or make the slab thinner.'
        )
    slab = small.repeat((*n, 1))
    if magnetic(slab) and not slab.get_initial_magnetic_moments().any():
        slab.set_initial_magnetic_moments(M.initial_moments(S.to_dict(slab), {'spin': True}))
    how = how if how in ('bond', 'near', 'touch') else start(at, unpaired, small)
    # the guest sits in the middle of the cell, so that pictures show what surrounds it
    centre = [(k // 2) / k for k in n]
    wanted = [x for x in sites if x['name'] in chosen] if chosen else sites[:MOST]
    if not wanted:
        raise ValueError('Choose at least one place.')
    if len(wanted) > MOST:
        raise ValueError(f'Choose at most {MOST} places for one run.')
    for x in sites:
        x['positions'] = lay(
            slab, at, [c + f / k for c, f, k in zip(centre, x['xy'], n)], how, x['kind'] == 'top'
        )
    top = max(x['positions'][:, 2].max() for x in sites)
    low = slab.positions[:, 2].min()
    for x in sites:
        x['positions'] = (x['positions'] + [0, 0, BELOW - low]).round(6).tolist()
    slab.positions[:, 2] += BELOW - low
    slab.cell[2, 2] = BELOW + top - low + ABOVE
    z = slab.positions[:, 2]
    lower = np.flatnonzero(z < (z.min() + z.max()) / 2 - 1e-3)
    held = [int(i) for i in lower] if hold else []
    first = slab + Atoms(at.symbols, positions=wanted[0]['positions'], magmoms=shares(unpaired, at.symbols))
    first.info.clear()
    places_ = [{k: x[k] for k in ('name', 'what', 'kind', 'positions')} for x in sites]
    extra = {
        'adsorb': {
            'guest': name,
            'formula': at.get_chemical_formula(),
            'unpaired': unpaired,
            'pose': pose,
            'turn': float(turn or 0),
            'start': how,
            'bare': len(slab),
            'held': held,
            'repeat': [int(k) for k in n],
            'magnetic': magnetic(slab),
            'all': [{k: x[k] for k in ('name', 'what', 'kind', 'xy')} for x in sites],
            'places': [{k: x[k] for k in ('name', 'what', 'kind', 'xy', 'positions')} for x in wanted],
        }
    }
    return first, extra, places_


def magnetic(slab):
    return any(e in MAGNETIC for e in set(slab.symbols))


def landing(at, q):
    """The answer to the builder on the Interfaces page. q: guest, pose, turn, apart, chosen, hold; and layer, or hkl, thickness and cut."""
    from . import builders
    from .tools import monolayer

    if S.vacuum_axis(at) is not None:
        surface, more = smallest(at), {}
    elif q.get('layer'):
        surface, more = monolayer(at), {}
    else:
        surface, more, _ = builders.surface(
            at,
            q['hkl'],
            float(q.get('thickness') or THICK),
            14.0,
            'auto',
            cut=int(q.get('cut') or 0),
            tip=True,
        )
    # A cut face stands for a thick crystal, a layer is all there is. A structure that came flat can be either: thicker than the layers of
    # known layered crystals (Bi2Te3: 7.6 A) it is taken for a slab, and the page lets the user decide.
    flat = S.vacuum_axis(at) is not None
    hold = np.ptp(stm.middle(surface).positions[:, 2]) > 8.0 if flat else not q.get('layer')
    if flat and q.get('hold') is not None:
        hold = bool(q['hold'])
    s, extra, places_ = build(
        surface,
        q['guest'],
        q.get('pose'),
        float(q.get('turn') or 0),
        float(q.get('apart') or APART),
        q.get('chosen') or None,
        hold=hold,
    )
    if not flat and not q.get('layer'):
        extra['hkl'], extra['cuts'] = [int(v) for v in q['hkl']], more['cuts']
    return s, extra, places_


# ---------------------------------------------------------------- the run
def parts(job):
    """The structures of a run: the free guest, a pair of its atoms where that is a gas, and the clean surface."""
    from .stability import GAS, _molecule

    x, s = job['extra']['adsorb'], job['structure']
    at = S.from_dict(s)
    n = x['bare']
    free = Atoms(at.symbols[n:], positions=at.positions[n:])
    e = free.symbols[0]
    pair = None
    if len(free) == 1 and e in GAS:
        pair = _molecule(Atoms(f'{e}2', positions=[[0, 0, 0], [0, 0, GAS[e]]]), 2 if e == 'O' else 0)
    clean = dict(s, atoms=s['atoms'][:n])
    clean.pop('moments', None)
    if x['magnetic'] and s.get('moments'):
        clean['moments'] = s['moments'][:n]
    return {'free': _molecule(free, x['unpaired']), 'pair': pair, 'clean': clean}


def shares(x, symbols):
    """The moments with which the atoms of a free guest start."""
    heavy = [i for i, e in enumerate(symbols) if e != 'H'] or list(range(len(symbols)))
    return [round(x / len(heavy), 6) if i in heavy else 0.0 for i in range(len(symbols))]


def starts(job, guest):
    """{element: moment} for programs that let every atom of an element start alike. guest: with the guest, or the clean surface alone."""
    s, n = job['structure'], job['extra']['adsorb']['bare']
    each = s.get('moments') or [0.0] * len(s['atoms'])
    return {a[0]: float(m) for a, m in list(zip(s['atoms'], each))[: None if guest else n] if m}


def check(job):
    """What is wrong with a run, in plain words, or None."""
    x = (job.get('extra') or {}).get('adsorb')
    if not x or not x.get('places'):
        return 'Put an atom or a molecule on a surface first: Interfaces, "Something lands on it".'
    if len(job['structure']['atoms']) != x['bare'] + len(x['places'][0]['positions']):
        return 'The structure was changed after the guest was put on it. Build it again.'
    return None


def orders(job):
    """What the run computes one after the other, for the table before the start."""
    x, q = job['extra']['adsorb'], parts(job)
    k, n = job['params']['kpts'], len(job['structure']['atoms'])
    out = [
        {
            'name': f'{x["formula"]} alone',
            'note': 'In an empty box.',
            'atoms': n - x['bare'],
            'kpts': [1, 1, 1],
        }
    ]
    if q['pair']:
        out.append(
            {'name': f'{x["formula"]}2', 'note': 'The gas it comes from.', 'atoms': 2, 'kpts': [1, 1, 1]}
        )
    held = f' {len(x["held"])} atoms are held.' if x['held'] else ''
    out.append({'name': 'Clean surface', 'note': held.strip(), 'atoms': x['bare'], 'kpts': k})
    return out + [
        {'name': y['name'], 'note': y['what'][0].upper() + y['what'][1:] + '.', 'atoms': n, 'kpts': k}
        for y in x['places']
    ]


# ---------------------------------------------------------------- results
def leaves(energy, rate=1.0):
    """The temperature (K) at which most guests leave a surface that is heated by `rate` K/s (Redhead 1962), for a guest held by `energy` (eV)."""
    if energy <= 0:
        return None
    t = energy / (BOLTZMANN * 30)
    for _ in range(50):
        t = energy / BOLTZMANN / (math.log(TRIES * t / rate) - 3.64)
    return float(t)


def exit_(alone, half):
    """How a guest leaves most easily: (energy in eV that keeps it, whether two leave together). alone, half: what it holds by, against itself in empty
    space and against half a molecule of its gas (None: it has none). Two atoms that meet pay twice `half` and are gone as one molecule."""
    return (2 * half, True) if half is not None and 2 * half < alone else (alone, False)


def stays(energy, temperature=300.0):
    """How long a guest stays on the surface on average, s."""
    return float(math.exp(min(700.0, energy / (BOLTZMANN * temperature))) / TRIES)


def summary(job, r):
    x, q = job['extra']['adsorb'], r.get('adsorb') or {}
    free, clean = q.get('free'), q.get('clean')
    if not free or not clean:
        return None
    n, cell = x['bare'], np.array(job['structure']['cell'])
    bare = Atoms(clean['symbols'], positions=clean['positions'], cell=cell, pbc=True)
    k = int(np.prod(x['repeat']))
    first = S.from_dict(job['structure'])[: n // k]  # one cell of the surface, as it was cut
    small = np.array([cell[i] / x['repeat'][i] for i in (0, 1)])
    first.set_cell([*small, cell[2]])
    ways, out = turns(first), []
    for p, y in zip(x['places'], q.get('places') or []):
        if y.get('energy') is None:
            out.append({'name': p['name'], 'what': p['what'], 'failed': y.get('failed') or 'not finished'})
            continue
        at = Atoms(y['symbols'], positions=y['positions'], cell=cell, pbc=True)
        start = np.array(p['positions'])
        low = int(np.argmin(start[:, 2]))
        tilted = np.ptp(start[:, 2]) > 0.3
        there = at.positions[n + low] if tilted else at.positions[n:].mean(axis=0)
        here = start[low] if tilted else start.mean(axis=0)
        f = there[:2] @ np.linalg.inv(small[:, :2])
        near = min(
            (between(R @ np.array(z['xy']) + t, f, small[:, :2]), z['name'])
            for z in x['all']
            for R, t in ways
        )
        d = at.get_all_distances(mic=True)[n:, :n]
        i, j = np.unravel_index(np.argmin(d), d.shape)
        moment = y.get('moment')
        if moment and not x['magnetic']:  # next to a surface without moments, up and down are the same
            moment = abs(moment)
        moved = np.linalg.norm(at.positions[:n] - bare.positions, axis=1)
        out.append(
            {
                'name': p['name'],
                'what': p['what'],
                'energy': y['energy'] - clean['energy'] - free['energy'],
                'against_pair': None
                if not q.get('pair')
                else y['energy'] - clean['energy'] - q['pair']['energy'] / 2,
                'slid': float(
                    between(
                        there[:2] @ np.linalg.inv(cell[:2, :2]),
                        here[:2] @ np.linalg.inv(cell[:2, :2]),
                        cell[:2, :2],
                    )
                ),
                'ends': near[1] if near[0] < 0.45 else 'between the places',
                'height': float(at.positions[n:, 2].min() - bare.positions[:, 2].max()),
                'bond': [at.symbols[n + int(i)], at.symbols[int(j)], float(d[i, j])],
                'lifts': float(moved.max()),
                'lifted': at.symbols[int(moved.argmax())],
                'moment': moment,
                'fmax': y.get('fmax'),
                'takes': y.get('takes'),
                'gap': y.get('gap'),
            }
        )
    done = [y for y in out if 'energy' in y]
    if not done:
        return None
    best = min(done, key=lambda y: y['energy'])
    stay = [y['energy'] for y in done if y['slid'] < 0.3]
    holds, together = exit_(-best['energy'], None if best['against_pair'] is None else -best['against_pair'])
    return {
        'guest': x['formula'],
        'places': out,
        'best': out.index(best),
        'takes': clean.get('takes'),
        'metal': bool((clean.get('gap') or {}).get('metal')),
        'relaxed': bool(q.get('relaxed')),
        'apart': float(
            min(
                np.linalg.norm(i * cell[0] + j * cell[1])
                for i in range(-2, 3)
                for j in range(-2, 3)
                if i or j
            )
        ),
        'per_cell': k,
        'step': max(stay) - min(stay) if len(stay) > 1 else None,
        'whole': len(x['places'][0]['positions']) > 1,
        'unpaired': x['unpaired'],
        'pair': bool(q.get('pair')),
        'together': together,
        'holds': holds,
        'leaves': leaves(holds),
        'stays': stays(holds) if holds > 0 else None,
    }


def headline(x):
    y = x['places'][x['best']]
    if y['energy'] > -0.005:
        return 'does not stick'
    return f'{one_in_text(y["ends"])}, {y["energy"]:.2f} eV'


def one_in_text(name):
    return name[0].lower() + name[1:]


def duration(t):
    """A time from picoseconds to years, in words."""
    for size, unit in (
        (3.156e7, 'years'),
        (86400, 'days'),
        (3600, 'hours'),
        (60, 'minutes'),
        (1, 's'),
        (1e-3, 'ms'),
        (1e-6, 'microseconds'),
        (1e-9, 'ns'),
    ):
        if t >= size:
            return f'{t / size:.2g} {unit}' if t / size < 1e4 else 'longer than anyone can wait'
    return f'{t / 1e-12:.2g} ps'


def sections(job, r, extra):
    x = summary(job, r) if (job.get('extra') or {}).get('adsorb') else None
    if not x:
        return []
    extra['adsorb'] = x
    y = x['places'][x['best']]
    sticks = y['energy'] < 0
    I = [
        item(
            'Adsorption energy',
            y['energy'],
            'eV',
            f'Below zero: {x["guest"]} sticks. Taking it off again costs this much'
            if sticks
            else f'Above zero: {x["guest"]} does not stick here by itself',
            'adsorption',
        ),
        item('Best place', y['ends'], '', f'{y["bond"][0]}–{y["bond"][1]} {y["bond"][2]:.2f} Å'),
    ]
    if x['pair']:
        I.append(
            item(
                f'Against half a molecule of {x["guest"]}2',
                y['against_pair'],
                'eV',
                f'Below zero: the surface can split {x["guest"]}2'
                if y['against_pair'] < 0
                else f'Above zero: atoms on this surface would rather leave as {x["guest"]}2',
            )
        )
    if y.get('takes') is not None and x['takes'] is not None:
        d = y['takes'] - x['takes']
        what = 'Work function' if x['metal'] else 'Ionisation potential'
        I.append(
            item(
                f'Change of the {what.lower()}',
                d,
                'eV',
                f'From {x["takes"]:.2f} to {y["takes"]:.2f} eV. '
                + (
                    'The guest pulls electrons outwards'
                    if d > 0.02
                    else 'The guest pushes electrons into the surface'
                    if d < -0.02
                    else 'Hardly any charge moves'
                ),
            )
        )
    out = [
        {
            'id': 'adsorb',
            'title': 'Where it sits',
            'items': I,
            'table': {
                'cols': [
                    'Place at the start',
                    'Place at the end',
                    'Energy (eV)',
                    *([f'Against ½ {x["guest"]}2 (eV)'] if x['pair'] else []),
                    'Nearest bond (Å)',
                    'Height (Å)',
                    'Surface atom moved by (Å)',
                    *(['Moment (μB)'] if any(p.get('moment') is not None for p in x['places']) else []),
                ],
                'rows': [
                    [
                        p['name'],
                        p['ends'],
                        f'{p["energy"]:.3f}',
                        *([f'{p["against_pair"]:.3f}'] if x['pair'] else []),
                        f'{p["bond"][0]}–{p["bond"][1]} {p["bond"][2]:.2f}',
                        f'{p["height"]:.2f}',
                        f'{p["lifted"]} {p["lifts"]:.2f}',
                        *(
                            ['' if p.get('moment') is None else f'{p["moment"]:.2f}']
                            if any(p.get('moment') is not None for p in x['places'])
                            else []
                        ),
                    ]
                    for p in sorted((p for p in x['places'] if 'energy' in p), key=lambda p: p['energy'])
                ],
            },
            'note': f'One {x["guest"]} for every {x["per_cell"]} cells of the surface; its copies are {x["apart"]:.1f} Å apart. Without vibrations, at zero temperature.',
        }
    ]
    if sticks:
        gas, J = f'{x["guest"]}2', []
        if x['holds'] <= 0:
            J.append(
                item(
                    'Leaves',
                    'when two meet',
                    '',
                    f'Two of these atoms gain {-x["holds"]:.2f} eV by leaving as {gas}. Only the barrier to form the molecule keeps them',
                )
            )
        else:
            J += [
                item(
                    'Leaves at about',
                    x['leaves'],
                    'K',
                    'When the surface is heated by 1 K per second (Redhead). '
                    + (f'Two atoms leave together as {gas}. ' if x['together'] else '')
                    + 'A barrier on the way in keeps it longer',
                ),
                item(
                    'Stays at 300 K for',
                    duration(x['stays']),
                    '',
                    'On average, if it shakes 10¹³ times a second'
                    + (' and another atom is always near' if x['together'] else ''),
                ),
            ]
        if x['step'] is not None:
            J.append(
                item(
                    'Largest difference between places',
                    1000 * x['step'],
                    'meV',
                    'A guest that wanders over the surface climbs about this much, or less',
                )
            )
        out.append({'id': 'adsorb_life', 'title': 'How long it stays', 'items': J})
    return out


def trust(extra, add):
    x = extra.get('adsorb')
    if not x:
        return
    y = x['places'][x['best']]
    slid = [p['name'] for p in x['places'] if p.get('slid', 0) > 0.45]
    if slid:
        add(
            'info',
            'It moved to another place',
            f'Started at "{", ".join(slid)}" and slid away: that place does not hold it. The table shows where it ended.',
        )
    failed = [p['name'] for p in x['places'] if 'failed' in p]
    if failed:
        add('warn', 'Missing places', f'No result for {", ".join(failed)}.')
    if not x['relaxed']:
        add(
            'warn',
            'Atoms as placed',
            'The atoms did not move, so the distance to the surface is a guess and the energies are too high.',
            {'label': 'Let the atoms move', 'params': {'options': {'relax': True}}},
        )
    rough = [
        f'{p["name"]} ({p["fmax"]:.2f} eV/Å)'
        for p in x['places']
        if x['relaxed'] and (p.get('fmax') or 0) > 0.1
    ]
    if rough:
        add(
            'warn',
            'Not at rest yet',
            f'Forces are left on: {", ".join(rough)}. These places hold it more firmly than computed.',
        )
    if x['apart'] < 6:
        add(
            'info',
            'A crowded surface',
            f'The copies are {x["apart"]:.1f} Å apart and may feel each other. For a single guest repeat with a larger distance.',
        )
    if x['whole'] and abs(y['energy']) < 0.35:
        add(
            'info',
            'A weak bond',
            'Most of it is van der Waals attraction, which PBE alone leaves out. Compare two ways of adding it, such as PBE+D3 and vdW-DF2.',
        )


def tables(row, T, extra):
    x = extra.get('adsorb')
    if x:
        T['adsorption'] = '\n'.join(
            [
                'start,end,energy_eV,energy_against_half_pair_eV,slid_A,height_A,nearest_bond,bond_A,surface_atom_moved_A,moment_muB,energy_to_take_an_electron_out_eV,largest_force_eV_per_A'
            ]
            + [
                row(
                    p['name'],
                    p['ends'],
                    p['energy'],
                    p['against_pair'],
                    p['slid'],
                    p['height'],
                    f'{p["bond"][0]}-{p["bond"][1]}',
                    p['bond'][2],
                    p['lifts'],
                    p.get('moment'),
                    p.get('takes'),
                    p.get('fmax'),
                )
                for p in x['places']
                if 'energy' in p
            ]
        )


def view(folder, n):
    """The way of the guest at one place, from where it was put to where it came to rest, for the 3D viewer (barrier.film)."""
    import os

    from .files import read_json

    job = read_json(os.path.join(folder, 'job.json'))
    r = read_json(os.path.join(folder, 'results.json'))['adsorb']
    x, clean = job['extra']['adsorb'], np.array(r['clean']['positions'])
    done = [(p, y) for p, y in zip(x['places'], r['places']) if y.get('energy') is not None]
    p, y = done[n]
    start = np.vstack([clean, p['positions']])
    return way(y['symbols'], job['structure']['cell'], start, np.array(y['positions']), x['bare'])


def way(symbols, cell, start, end, bare):
    """Two pictures of a surface with a guest: the drawing of the second, and how far each drawn atom stands from it in the first."""
    at = Atoms(symbols, positions=end, cell=cell, pbc=True)
    back = start - end
    lost = np.round(back @ np.linalg.inv(at.cell[:]))  # a program may have moved an atom to the next cell
    lost[:, 2] = 0
    back = back - lost @ at.cell[:]
    v = piece(at, bare)
    owner = v['owner']
    return {
        'view': v,
        'off': [back[owner].round(4).tolist(), np.zeros((len(owner), 3)).tolist()],
        'movers': [i for i, a in enumerate(owner) if a >= bare],
    }


def piece(at, bare, deep=7.5):
    """What the 3D viewer shows: one guest, and around it a square piece of the surface, down to `deep` A below its top. Without the cell and its empty
    space, in which everything would look small. 'owner': which atom of `at` each drawn one is."""
    guest = at.positions[bare:]
    middle = guest.mean(axis=0)
    wide = max(13.0, 8.0 + np.ptp(guest[:, :2], axis=0).max())
    cell, top = at.cell[:], at.positions[:bare, 2].max()
    far = [
        math.ceil(wide * np.linalg.norm(v) / abs(np.linalg.det(cell[:2, :2]))) + 1 for v in (cell[1], cell[0])
    ]
    u = cell[0] / np.linalg.norm(cell[0])
    square = np.array([u, np.cross([0, 0, 1], u)])
    X, owner = [], []
    for i, j in itertools.product(range(-far[0], far[0] + 1), range(-far[1], far[1] + 1)):
        for a in range(bare):
            p = at.positions[a] + i * cell[0] + j * cell[1]
            # a little off the atoms, so that no row is cut in two
            if p[2] > top - deep and np.all(np.abs(square @ (p - middle) + 0.013) < wide / 2):
                X.append(p)
                owner.append(a)
    X = np.array(X + list(guest)) - [*middle[:2], 0]
    owner = np.array(owner + list(range(bare, len(at))))
    ions = S.bonded(at)[3][owner]
    return {
        'cell': cell.tolist(),
        'nocell': True,
        'atoms': [[at.symbols[int(a)], *np.round(x, 4).tolist()] for a, x in zip(owner, X)],
        'bonds': S._bonds(X, at.numbers[owner], ions, S.long_bonds(at)),
        'owner': owner.tolist(),
    }
