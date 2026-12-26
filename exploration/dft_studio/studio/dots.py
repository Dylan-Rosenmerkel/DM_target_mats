"""Quantum dots: a piece of a crystal a few nanometres wide, its surface closed by other atoms, alone or side by side in a film.

A dot is cut out of the ideal crystal by a sphere or by planes. Atoms that hang on by too few bonds fall off. What is left has open bonds, and those put
states into the gap that have nothing to do with the size of the dot, so they are closed:

    a crystal of group IV    hydrogen on every cut bond
    everything else          the electrons are counted: every atom takes or gives as many as in the crystal, and halogens (one electron taken) or hydrogen
                             (one given) make up for what is missing. Halogens go to places where the crystal would have had its next anion.

Lengths in A, energies in eV."""

import itertools
import math

import numpy as np
from ase import Atoms
from ase.data import atomic_numbers, covalent_radii
from scipy.spatial import cKDTree

from . import advisor
from . import structures as S
from . import tools as T

MOST = 400  # atoms
CLOSE = 1.3  # A: hydrogen atoms nearer to each other than this would form a molecule
HALOGENS = ('F', 'Cl', 'Br', 'I')
FOUR = {'C', 'Si', 'Ge', 'Sn'}
# electrons that an atom gives (+) or takes (-), the usual one first
GIVES = {
    **dict.fromkeys(['Li', 'Na', 'K', 'Rb', 'Cs', 'Ag'], (1,)),
    **dict.fromkeys(['Be', 'Mg', 'Ca', 'Sr', 'Ba', 'Zn', 'Cd', 'Hg'], (2,)),
    **dict.fromkeys(['B', 'Al', 'Ga', 'Sc', 'Y', 'La'], (3,)),
    **dict.fromkeys(['Zr', 'Hf'], (4,)),
    **dict.fromkeys(['Mo', 'W'], (4, 6)),
    **dict.fromkeys(['Nb', 'Ta', 'V'], (5, 4, 3)),
    **dict.fromkeys(['Mn', 'Co', 'Ni'], (2, 3, 4)),
    **dict.fromkeys(['Cr', 'Fe'], (3, 2)),
    'Cu': (1, 2),
    'In': (3, 1),
    'Tl': (1, 3),
    'Pb': (2, 4),
    'Sn': (2, 4),
    'Ge': (2, 4),
    'Si': (4,),
    'Ti': (4, 3),
    'Bi': (3, 5),
}
TAKES = {'O': 2, 'S': 2, 'Se': 2, 'Te': 2, 'N': 3, 'P': 3, 'As': 3, 'Sb': 3, 'F': 1, 'Cl': 1, 'Br': 1, 'I': 1}
# families of planes that bound the dot, with their distances from the centre relative to each other
SHAPES = {
    'sphere': None,
    'cube': {(1, 0, 0): 1.0},
    'octahedron': {(1, 1, 1): 1.0},
    'truncated': {(1, 0, 0): 1.0, (1, 1, 1): 1.0},
    'dodecahedron': {(1, 1, 0): 1.0},
    'tetrahedron': {(1, 1, 1): 1.0},
    'tetrahedron2': {(-1, -1, -1): 1.0},
    'block': {(1, 0, 0): 1.0, (0, 1, 0): 1.0, (0, 0, 1): 1.0},
    # flakes of a single layer
    'hexagon': {(1, 0, 0): 1.0},
    'hexagon2': {(1, 1, 0): 1.0},
    'triangle': {(1, 0, 0): 1.0},
    'triangle2': {(-1, 0, 0): 1.0},
}
ONE_WAY = (
    'tetrahedron',
    'tetrahedron2',
    'triangle',
    'triangle2',
)  # the inversion turns them into another shape
FILMS = ('single', 'square', 'hexagonal', 'solid')


# ---------------------------------------------------------------- the electrons
def charges(at):
    """Electrons that every element of a crystal gives (+) or takes (-), such that the crystal is neutral. None for metals, for crystals of a single
    element and for those of group IV, whose atoms share their electrons evenly."""
    names, counts = np.unique(at.get_chemical_symbols(), return_counts=True)
    names, counts = names.tolist(), counts.tolist()
    if len(names) < 2 or set(names) <= FOUR:
        return None
    takers = {e for e in names if e in TAKES}
    if not takers:
        return None
    ways = [[-TAKES[e]] if e in takers else list(GIVES.get(e, ())) for e in names]
    for way in sorted(itertools.product(*ways), key=lambda w: sum(L.index(q) for L, q in zip(ways, w))):
        if sum(q * n for q, n in zip(way, counts)) == 0:
            return dict(zip(names, way))
    return None


# ---------------------------------------------------------------- cutting
def centres(at):
    """Places a dot may be centred on, as [{name, at}] in fractions of this cell: every kind of atom, the middle of a bond, and the hole that is farthest
    from all atoms. What the dot is made of depends on it: around the hole of rock salt there are as many atoms of one kind as of the other."""
    f, known = at.get_scaled_positions(), None
    if S.spglib is not None:
        known = S.spglib.get_symmetry_dataset((at.cell[:], f, at.numbers), symprec=1e-3)
    kind = np.arange(len(at)) if known is None else known.equivalent_atoms
    out = [{'name': f'on {at.symbols[a]}', 'at': f[a].tolist()} for a in np.unique(kind)]
    i, _, D = _neighbours(at)
    if len(i):
        b = int(np.argmin(np.linalg.norm(D, axis=1)))
        out.append(
            {
                'name': 'on a bond',
                'at': ((at.positions[i[b]] + D[b] / 2) @ np.linalg.inv(at.cell[:])).tolist(),
            }
        )
    if S.vacuum_axis(at) is None:
        out.append({'name': 'on a hole', 'at': _hole(at).tolist()})
    else:
        out += _rings(at)
    return out


def _rings(at):
    """The middle of the rings of a layer such as graphene: the point in its plane that is farthest from all atoms, seen from above."""
    flat = S.vacuum_axis(at)
    f, up = at.get_scaled_positions(), at.cell[flat] / np.linalg.norm(at.cell[flat])
    grid = np.array([m for m in itertools.product(np.arange(12) / 12, repeat=3) if m[flat] == 0])
    near = np.array([m for m in itertools.product((-1, 0, 1), repeat=3) if m[flat] == 0])
    atoms = (f[:, None] + near[None]).reshape(-1, 3) @ at.cell[:]
    points = grid @ at.cell[:]
    d = np.linalg.norm(np.cross(points[:, None] - atoms[None], up), axis=-1).min(axis=1)
    place = grid[int(np.argmax(np.round(d, 6)))].copy()
    place[flat] = f[:, flat].mean()
    return [{'name': 'on a ring', 'at': place.tolist()}]


def _hole(at, points=12):
    """The point of a cell that is farthest from all atoms, in fractions."""
    grid = np.array(list(itertools.product(np.arange(points) / points, repeat=3)))
    near = np.array(list(itertools.product((-1, 0, 1), repeat=3)))
    atoms = (at.get_scaled_positions()[:, None] + near[None]).reshape(-1, 3) @ at.cell[:]
    d = cKDTree(atoms).query(grid @ at.cell[:])[0]
    return grid[int(np.argmax(np.round(d, 6)))]


def shapes(at):
    """The shapes that the planes of this crystal can close, and the sphere: [{id, name}]."""
    n = {i: len(_family(at, next(iter(SHAPES[i])), i)) for i in SHAPES if SHAPES[i]}
    if S.vacuum_axis(at) is not None:
        out = {'sphere': 'Disc'}
        if n['hexagon'] == 6:
            out |= {'hexagon': 'Hexagon with (100) edges', 'hexagon2': 'Hexagon with (110) edges'}
        if n['triangle'] == 3:
            out |= {'triangle': 'Triangle with (100) edges', 'triangle2': 'Triangle with (−100) edges'}
    elif n['octahedron'] == 8 and n['cube'] == 6:
        out = {'sphere': 'Sphere', 'cube': 'Cube', 'octahedron': 'Octahedron'}
        out |= {'truncated': 'Octahedron without corners', 'dodecahedron': 'Rhombic dodecahedron'}
        if n['tetrahedron'] == 4:
            out |= {
                'tetrahedron': 'Tetrahedron with (111) faces',
                'tetrahedron2': 'Tetrahedron with (−1−1−1) faces',
            }
    else:
        out = {'sphere': 'Sphere', 'block': 'Block with (100), (010) and (001) faces'}
    return [{'id': i, 'name': name} for i, name in out.items()]


def _family(at, hkl, shape=''):
    """All planes that the symmetries make from one. The inversion counts even where the crystal lacks it, except for the shapes in ONE_WAY."""
    from . import facets

    if shape in ONE_WAY and S.spglib is not None:
        found = S.spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
        if found:
            return facets.family(tuple(hkl), np.array(found['rotations']))
    return facets.family(tuple(hkl), facets.symmetries(at)[0])


def normals(at, shape):
    """The planes around a dot that takes as much space as a sphere of radius 1, or around a flake with the area of such a circle: unit vectors along their
    normals, their distances from the centre, and the distance of the farthest corner. shape: a name from SHAPES, or {(h, k, l): relative distance}."""
    from . import facets

    faces, flat = SHAPES[shape] if isinstance(shape, str) else shape, S.vacuum_axis(at)
    # families may share planes, such as (100) and (010) of a hexagonal crystal: the nearer one counts
    near = {h: r for hkl, r in sorted(faces.items(), key=lambda f: -f[1]) for h in _family(at, hkl, shape)}
    N = [(np.array(h) @ np.linalg.inv(at.cell[:]).T, reach) for h, reach in near.items()]
    if flat is not None:  # two lids, so that the edges of a flake close a body
        N += [(at.cell[flat], 1.0), (-at.cell[flat], 1.0)]
    far = np.array([reach for _, reach in N], float)
    N = np.array([n / np.linalg.norm(n) for n, _ in N])
    planes = facets.body(N, far)
    if not planes:
        raise S.StructureError(
            'These planes do not close a body. Add a family of planes that crosses the others.'
        )
    volume = sum(facets.polygon_area(P) * far[i] / 3 for i, P in planes)
    if flat is None:
        scale = (4 / 3 * math.pi / volume) ** (1 / 3)
        return N, scale * far, scale * max(float(np.linalg.norm(P, axis=1).max()) for _, P in planes)
    scale = (math.pi / (volume / 2)) ** 0.5
    corner = max(float(np.linalg.norm(np.cross(P, N[-1]), axis=1).max()) for _, P in planes)
    return N[:-2], scale * far[:-2], scale * corner


class Core:
    """The atoms of a crystal inside a sphere or a body bounded by planes, as places of its lattice: (atom of the cell, cell along a, b, c).

    width: diameter of the sphere, or of the sphere that takes as much space; for a flake of a single layer, of the circle. period: numbers of cells after which the dot repeats along a, b and c (0: it does not). Dots wider than that grow into each other."""

    def __init__(self, crystal, shape, width, centre, period=(0, 0, 0)):
        self.crystal, self.period = crystal, np.array(period, int)
        self.middle = np.asarray(centre, float) @ crystal.cell[:]
        i, j, D = _neighbours(crystal)
        f = crystal.get_scaled_positions(wrap=False)
        shift = np.rint((crystal.positions[i] + D) @ np.linalg.inv(crystal.cell[:]) - f[j]).astype(int)
        self.next = [
            [(int(b), *map(int, s)) for a, b, s in zip(i, j, shift) if a == n] for n in range(len(crystal))
        ]
        faces = None if shape == 'sphere' else normals(crystal, shape)
        reach = width / 2 * (1 if faces is None else faces[2])
        flat = S.vacuum_axis(crystal)
        self.normal = None if flat is None else crystal.cell[flat] / np.linalg.norm(crystal.cell[flat])
        inside = {
            self.home(k)
            for k, x in self._around(reach)
            if (np.linalg.norm(x) if faces is None else np.max(faces[0] @ x / faces[1])) < width / 2 + 1e-6
        }
        # an atom that kept a single bond, or two of eight, would fall off
        least = [min(3, max(math.ceil(len(b) / 3), min(2, len(b)))) for b in self.next]
        while loose := {k for k in inside if sum(q in inside for q in self.bonds(k)) < least[k[0]]}:
            inside -= loose
        self.places = sorted(
            inside, key=lambda k: (round(float(np.linalg.norm(self.where(k) - self.middle)), 6), k)
        )

    def home(self, k):
        """The same place in the first repeat."""
        return (k[0], *(int(n % p) if p else int(n) for n, p in zip(k[1:], self.period)))

    def where(self, k):
        return self.crystal.positions[k[0]] + np.array(k[1:]) @ self.crystal.cell[:]

    def bonds(self, k, folded=True):
        """The places to which an atom is bonded in the crystal."""
        out = [(b, k[1] + x, k[2] + y, k[3] + z) for b, x, y, z in self.next[k[0]]]
        return [self.home(q) for q in out] if folded else out

    def _around(self, reach):
        """The places of the lattice at most this far from the centre, with their vectors from there; in a layer, seen from above."""
        cell = self.crystal.cell[:]
        f = self.middle @ np.linalg.inv(cell)
        n = reach * np.linalg.norm(np.linalg.inv(cell), axis=0) + 1
        cells = [range(math.floor(a - b) - 1, math.ceil(a + b) + 1) for a, b in zip(f, n)]
        if self.normal is not None:
            cells[S.vacuum_axis(self.crystal)] = [0]
        for shift in itertools.product(*cells):
            for a in range(len(self.crystal)):
                x = self.where((a, *shift)) - self.middle
                if self.normal is not None:
                    x = x - x @ self.normal * self.normal
                if np.linalg.norm(x) < reach + 1e-6:
                    yield (a, *shift), x

    def cut(self):
        """The bonds that were cut: {place outside: [places inside that were bonded to it]}, not folded back, so that the vectors are right."""
        out, inside = {}, set(self.places)
        for k in self.places:
            for q in self.bonds(k, folded=False):
                if self.home(q) not in inside:
                    out.setdefault(self.home(q), []).append((k, q))
        return out


def _neighbours(at):
    """The bonds of a crystal: (i, j, vectors). Where the electrons are counted, only those between atoms that give and atoms that take."""
    i, j, D = S.neighbours(at)
    if q := charges(at):
        sign = np.array([q[e] for e in at.get_chemical_symbols()])
        keep = sign[i] * sign[j] < 0
        i, j, D = i[keep], j[keep], D[keep]
    return i, j, D


# ---------------------------------------------------------------- closing the surface
def _length(a, b):
    return covalent_radii[atomic_numbers[a]] + covalent_radii[atomic_numbers[b]]


def _seat(core, bonds, element):
    """Where a halogen goes that takes the place of an anion outside the dot: as far from its neighbours as its size asks for, straight outwards."""
    inner = np.array([core.where(k) for k, _ in bonds])
    outer = core.where(bonds[0][1])
    # bonds of a dot that repeats may reach the same place from both sides of the cell
    inner = inner + outer - np.array([core.where(q) for _, q in bonds])
    d = outer - inner
    away = d.sum(axis=0)
    away = away / np.linalg.norm(away) if np.linalg.norm(away) > 1e-6 else np.zeros(3)
    old = core.crystal.symbols[bonds[0][1][0]]
    want = (
        np.linalg.norm(d, axis=1).mean()
        + covalent_radii[atomic_numbers[element]]
        - covalent_radii[atomic_numbers[old]]
    )
    x = outer.copy()
    for _ in range(20):
        now = np.linalg.norm(x - inner, axis=1)
        slope = float(((x - inner) @ away / now).mean())
        if slope < 0.05:  # surrounded on all sides
            break
        x = x + away * (want - now.mean()) / slope
    return x


def close(core, closing='auto', cover='auto'):
    """The atoms that close the surface: (symbols, positions, notes). notes: charge (electrons missing (-) or too many (+) in what was cut), left (after
    closing) and how ('bonds', 'electrons' or 'open').

    closing: 'auto', 'none', 'H' or a halogen. cover: 'least' (only what the electrons need), 'full' (halogens on the cations and hydrogen on the anions,
    as many as fit) or 'auto': full for crystals with four bonds per atom, whose open bonds are strong, and least for the others."""
    names, cut, q = core.crystal.get_chemical_symbols(), core.cut(), charges(core.crystal)
    total = None if q is None else sum(q[names[k[0]]] for k in core.places)
    if closing == 'none' or not cut or (closing == 'auto' and q is None and not set(names) <= FOUR):
        return [], np.zeros((0, 3)), {'charge': total, 'left': total, 'how': 'open'}
    if q is None:  # one atom on every cut bond
        e = 'H' if closing == 'auto' else closing
        ends = [(k, out) for bonds in cut.values() for k, out in bonds]
        return (
            [e] * len(ends),
            np.array([_end(core, *b, e) for b in ends]),
            {'charge': 0, 'left': 0, 'how': 'bonds'},
        )
    if cover == 'auto':
        cover = 'full' if max(len(b) for b in core.next) <= 4 else 'least'
    taker = closing if closing in HALOGENS else next((e for e in names if e in HALOGENS), 'Cl')
    # hydrogen gives an electron to an anion. On a halide it would leave as an acid: there more of the cation with the smallest charge does it
    salt = {e for e in names if q[e] < 0} <= set(HALOGENS)
    giver = min((e for e in q if q[e] > 0), key=lambda e: (q[e], e)) if salt else 'H'
    worth = q[giver] if salt else 1
    seats, kinds = [], []
    for out, bonds in cut.items():
        mine = [b for b in bonds if q[names[b[0][0]]] > 0]
        if q[names[out[0]]] < 0 and mine:
            seats.append(_seat(core, mine, taker))
            kinds.append(taker)
        others = [b for b in bonds if q[names[b[0][0]]] < 0]
        if salt and others and names[out[0]] == giver:
            seats.append(core.where(others[0][1]))
            kinds.append(giver)
        elif not salt:
            seats += [_end(core, *b, 'H') for b in others]
            kinds += ['H'] * len(others)
    seats, kinds = np.array(seats).reshape(-1, 3), np.array(kinds, dtype=object)
    own = np.array([float(q[names[k[0]]]) for k in core.places])
    repeat = core.period[:, None] * core.crystal.cell[:] if core.period.any() else np.zeros((3, 3))
    room = _Room(seats, kinds, [core.where(k) for k in core.places], own, repeat)
    takers, givers = np.flatnonzero(kinds == taker), np.flatnonzero(kinds == giver)
    n = max(0, total)
    if cover == 'full':
        n = max(n, min(len(takers), total + worth * len(givers)))
    while True:
        first = room.fill(takers, -1, n, [])
        want = (len(first) - total) // worth
        also = room.fill(givers, worth, want, first)
        if len(also) >= want or len(first) <= max(0, total):
            break
        n = len(first) - 1  # no room for as many hydrogen atoms as that many halogens ask for
    chosen = first + also
    left = total - len(first) + worth * len(also)
    return kinds[chosen].tolist(), seats[chosen], {'charge': total, 'left': left, 'how': 'electrons'}


def _end(core, inner, outer, element):
    """Where an atom goes that ends the cut bond between these two places."""
    d = core.where(outer) - core.where(inner)
    return core.where(inner) + d / np.linalg.norm(d) * _length(core.crystal.symbols[inner[0]], element)


class _Room:
    """Seats for the atoms that close a surface, and which of them are taken: those where point charges have the lowest energy, found one by one and then
    by exchanging. Two atoms never sit closer than atoms that do not bond."""

    def __init__(self, seats, kinds, atoms, own, repeat):
        copies = {tuple(np.round(np.array(n) @ repeat, 8)) for n in itertools.product((-1, 0, 1), repeat=3)}

        def distance(a, b):
            return np.min(
                [np.linalg.norm(a[:, None] - b[None] - np.array(c), axis=-1) for c in sorted(copies)], axis=0
            )

        self.field = (own / np.maximum(distance(seats, np.array(atoms)), 0.5)).sum(axis=1)
        d = distance(seats, seats)
        np.fill_diagonal(d, np.inf)
        limit = np.array(
            [[CLOSE if a == b == 'H' else 1.15 * _length(a, b) for b in kinds] for a in kinds]
        ).reshape(d.shape)
        self.near, self.push = d < limit, 1 / np.maximum(d, 0.5)

    def fill(self, seats, charge, number, others):
        """`number` of these seats for ions of this charge, next to `others`, seats taken by ions of the charge -1. Fewer, where no more fit."""
        seats = [s for s in seats.tolist() if not self.near[s, others].any()]
        field = charge * (self.field - self.push[:, others].sum(axis=1))
        push = charge**2 * self.push + np.where(self.near, 1e6, 0)
        taken = []
        while len(taken) < min(number, len(seats)):
            free = [s for s in seats if s not in taken]
            cost = np.round(field[free] + push[free][:, taken].sum(axis=1), 9)
            if cost.min() > 1e5:
                break
            taken.append(free[int(np.argmin(cost))])
        for _ in range(10 * len(taken)):
            free = [s for s in seats if s not in taken]
            if not free:
                break
            alone = (
                field[:, None] + push[:, taken].sum(axis=1)[:, None] - push[:, taken]
            )  # energy of a seat once one of the taken ones is empty
            gain = np.round(alone[free] - alone[taken, np.arange(len(taken))], 9)
            f, k = np.unravel_index(int(np.argmin(gain)), gain.shape)
            if gain[f, k] > -1e-6:
                break
            taken[k] = free[f]
        return sorted(taken)


# ---------------------------------------------------------------- the dot and its film
def start(at):
    """Which of centres() to begin with: an atom or a hole around which there are as many electrons given as taken, or else the first atom that gives."""
    crystal = body_of(at)
    ways, q = centres(crystal), charges(crystal)
    if q is None:  # the hexagons of graphene are most regular around a ring
        return next((n for n, w in enumerate(ways) if w['name'] == 'on a ring'), 0)
    some = [n for n, w in enumerate(ways) if w['name'] != 'on a bond']
    for n in some:
        core = Core(crystal, 'sphere', 14.0, ways[n]['at'])
        if core.places and sum(q[crystal.symbols[k[0]]] for k in core.places) == 0:
            return n
    return next((n for n in some if q.get(ways[n]['name'].removeprefix('on ')) == max(q.values())), 0)


def body_of(at):
    """The cell a dot is cut from: the conventional one, whose axes people mean by Miller indices. A single layer stays as it is."""
    return at if S.vacuum_axis(at) is not None else S.conventional(at)


def _turned(crystal, X, up, turn):
    """Positions turned so that the planes with the Miller indices `up` lie flat and the shortest lattice vector in them runs along x, and then by `turn`
    degrees about the normal."""
    cell = crystal.cell[:]
    n = np.array(up) @ np.linalg.inv(cell).T
    n /= np.linalg.norm(n)
    steps = [np.array(m) @ cell for m in itertools.product(range(-2, 3), repeat=3) if any(m)]
    flat = [v for v in steps if abs(v @ n) < 1e-6 * np.linalg.norm(v)]
    # among equally short ones the one nearest to the x axis, so that a cube stays as it is
    x = (
        min(flat, key=lambda v: (round(np.linalg.norm(v), 4), round(-v[0] / np.linalg.norm(v), 4), -v[1]))
        if flat
        else np.eye(3)[0]
    )
    x = x - (x @ n) * n
    x /= np.linalg.norm(x)
    a = math.radians(turn)
    y = np.cross(n, x)
    return X @ np.array([math.cos(a) * x + math.sin(a) * y, math.cos(a) * y - math.sin(a) * x, n]).T


def _shifts(film, length, tall):
    """The lattice of a film with this distance between the dots, and the ways from one dot to its neighbours."""
    a = np.array([length, 0, 0])
    b = (
        np.array([0, length, 0])
        if film != 'hexagonal'
        else np.array([-length / 2, math.sqrt(3) / 2 * length, 0])
    )
    cell = np.array([a, b, [0, 0, tall]])
    return cell, [np.array(m) @ cell[:2] for m in ((1, 0), (0, 1), (1, 1), (1, -1))]


def _room(X, radii, shift):
    """Space left between a dot and its copy: the smallest distance between two of their atoms, less the van der Waals radii of the two."""
    d = np.linalg.norm(X[:, None] - X[None] - shift, axis=-1)
    return float((d - radii[:, None] - radii[None]).min())


def build(
    at,
    shape='sphere',
    width=14.0,
    centre=None,
    closing='auto',
    cover='auto',
    film='single',
    space=0.0,
    up=(0, 0, 1),
    turn=0.0,
    cells=0,
    vacuum=6.0,
):
    """A quantum dot, alone or repeated.

    width: diameter of the sphere that takes as much space. centre: a number from centres(). film: 'single', 'square', 'hexagonal' or 'solid' (square layers
    on top of each other). space: between the atoms of neighbouring dots beyond the point where they touch. vacuum: empty space around a dot or above a film, beyond the same point;
    in silicon the gap has settled within 1 meV when the atoms are 7 A apart. up, turn: see _turned(). cells: the dots share
    one crystal and repeat after this many of its cells, so that wide ones grow into each other (0: every dot is for itself).

    info of the result: zones (of every atom: 0 inside, 1 with a cut bond, 2 closing one), shape, width, core (its formula), diameter (of a sphere with the volume of the crystal's atoms in it), closing (formula), charge,
    left and how (see close()), film, period (distance between neighbouring dots), extent (along x, y, z), inner (number of atoms that are the dot; those
    after them close it), unpaired (electrons, see there; they are shared among the atoms as starting moments)."""
    if film not in FILMS:
        raise S.StructureError(f'"{film}" is not an arrangement of dots.')
    crystal = body_of(at)
    ways = centres(crystal)
    first = start(at) if centre is None else int(centre)
    cells = int(cells) if film != 'single' else 0
    period = (cells, cells, cells if film == 'solid' else 0)
    # around some places nothing small holds together: without a wish for one of them take the next
    for way in [ways[first]] + [w for w in ways if centre is None and w is not ways[first]]:
        core = Core(crystal, shape, float(width), way['at'], period)
        if len(core.places) > 1:
            break
    else:
        raise S.StructureError(
            'Nothing is left of a dot this small: every atom in it would hang on by one bond. Make it wider.'
        )
    if len(core.places) > MOST:
        raise S.StructureError(
            f'This dot has {len(core.places)} atoms without those that close its surface. Studio takes up to {MOST} in all: make it smaller.'
        )
    symbols, places, notes = close(core, closing, cover)
    names = [crystal.symbols[k[0]] for k in core.places]
    X = np.vstack([[core.where(k) for k in core.places], places]) - core.middle
    out = Atoms(names + symbols, positions=X)
    if len(out) > MOST:
        raise S.StructureError(f'This dot has {len(out)} atoms. Studio takes up to {MOST}: make it smaller.')
    radii = T.vdw(out.get_chemical_symbols())
    if cells:
        if S.vacuum_axis(at) is None and abs(crystal.cell[:] - np.diag(crystal.cell.lengths())).max() > 1e-3:
            raise S.StructureError(
                'Dots that share one crystal are built only for crystals with a rectangular cell.'
            )
        cell = np.diag(crystal.cell.lengths() * np.maximum(period, 1))
        length = float(cell[0, 0])
        along = np.array(period) > 0
        X[:, along] -= np.round(X[:, along] / cell.diagonal()[along]) * cell.diagonal()[along]
        X[:, 2] -= (X[:, 2].min() + X[:, 2].max()) / 2
    else:
        X = _turned(crystal, X, up, turn)
        X -= (X.min(axis=0) + X.max(axis=0)) / 2
        length, cell = _apart(X, radii, film, space, vacuum)
    tall = np.ptp(X[:, 2]) + 2 * radii.max()
    if film != 'solid':
        cell[2, 2] = tall + vacuum
    out.set_cell(cell)
    out.pbc = True
    out.positions = X + cell.sum(axis=0) / 2
    volume = (
        S.primitive(crystal).get_volume() / len(S.primitive(crystal)) if S.vacuum_axis(at) is None else None
    )
    whole = set(core.places)
    single = unpaired(out, core) if symbols else 0
    if single:
        share = np.zeros(len(out))
        share[: len(names)] = round(single / len(names), 3)
        share[0] += round(single - share.sum(), 3)  # structures keep four digits, and the run keeps the sum
        out.set_initial_magnetic_moments(share)
    out.info.update(
        shape=shape if isinstance(shape, str) else 'faces',
        width=float(width),
        centre=way['name'],
        core=S.write_formula(names),
        diameter=float((6 * len(names) * volume / math.pi) ** (1 / 3)) if volume else None,
        closing=S.write_formula(symbols) if symbols else '',
        film=film,
        period=length if film != 'single' else None,
        cells=cells,
        space=float(space),
        extent=np.ptp(X, axis=0).tolist(),
        inner=len(names),
        unpaired=single,
        zones=[int(any(q not in whole for q in core.bonds(k))) for k in core.places] + [2] * len(symbols),
        **notes,
    )
    return out


def unpaired(out, core):
    """How many electrons of a dot cannot pair up. An odd number of electrons leaves one. In a flake of graphene every atom gives one electron to the bonds
    that reach across the flake, and as many stay single as one of its two sublattices has more atoms than the other (Lieb 1989): two in a small triangle,
    though the number of electrons is even."""
    odd = int(sum(out.numbers)) % 2
    if set(core.crystal.symbols) != {'C'} or any(len(core.bonds(k)) != 3 for k in core.places):
        return odd
    side, whole = {}, set(core.places)
    for first in core.places:  # neighbours are on opposite sides
        todo = [first] if first not in side else []
        side.setdefault(first, 1)
        while todo:
            k = todo.pop()
            for q in core.bonds(k):
                if q in whole and q not in side:
                    side[q] = -side[k]
                    todo.append(q)
    return abs(sum(side.values()))


def _apart(X, radii, film, space, vacuum):
    """(distance between neighbouring dots, cell) with this much space between their atoms."""
    size = np.ptp(X, axis=0) + 2 * radii.max()
    if film == 'single':
        return None, np.diag(size + vacuum)

    def free(length):
        return min(_room(X, radii, s) for s in _shifts(film, length, 1.0)[1])

    low, high = 0.0, 2 * float(np.hypot(*size[:2])) + abs(space)
    while high - low > 1e-3:
        mid = (low + high) / 2
        low, high = (low, mid) if free(mid) >= space else (mid, high)
    tall = 0.0
    if film == 'solid':
        top = 2 * size[2] + abs(space)
        while top - tall > 1e-3:
            mid = (tall + top) / 2
            tall, top = (tall, mid) if _room(X, radii, np.array([0, 0, mid])) >= space else (mid, top)
        tall = top
    return high, _shifts(film, high, tall)[0]


def dot(at, dk=0.2, **kw):
    """-> (dot or film, extra of the job, k-points): everything a run of the goal 'dots' needs. kw: see build(). dk: distance between k-points, 1/A."""
    out = build(at, **kw)
    flat = {'single': (0, 1, 2), 'solid': ()}.get(out.info['film'], (2,))
    return (
        out,
        {'crystal': S.to_dict(S.primitive(at)), 'info': dict(out.info)},
        advisor.kgrid(out.cell[:], dk, flat),
    )
