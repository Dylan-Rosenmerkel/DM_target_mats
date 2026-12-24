"""Bonds and charges: how many electrons each atom holds, where electrons went when the atoms bonded, and what kind of bonds they form.

An engine leaves density.npz in the folder of a run:
    n         valence electrons per cubic Angstrom on a grid through the cell; its integral is exact
    elf       electron localisation function, 0 to 1, on a grid of its own (if the program gives it)
    spin      electrons with spin up minus those with spin down, on the grid of n (runs with magnetic moments)
    r_X, n_X  the valence density of the free atom X against the distance (Angstrom), as this program describes the atom

Two ways to divide the electrons among the atoms, both of the density alone:
  * Bader: every point belongs to the atom at the top of the density uphill from it. A point passes its electrons to its higher neighbours through the
    faces of the grid's Voronoi cells, which has no preferred directions in any lattice (Yu and Trinkle, J. Chem. Phys. 134, 064111 (2011)). The hills are those of all electrons: the inner shells of free atoms (data/atoms.json) are added to find the borders, and only there.
  * Hirshfeld: every point is shared in the ratio of the free atoms' densities at that point (Theor. Chim. Acta 44, 129 (1977))."""

import base64
import functools
import itertools
import os
import tempfile

import numpy as np
from ase.data import covalent_radii
from ase.io.cube import write_cube
from ase.units import Bohr

from . import structures as S
from .files import data, fingerprint, read_json, stored
from .planewave.bonds import close

VERSION = 2
EMPTY = 1e-3  # electrons per cubic Angstrom: thinner than this is vacuum and belongs to nobody
FINE = 0.06  # Angstrom: the grid on which space is divided. Charges then lie within 0.02 electrons of those on a very fine grid
POINTS = 2e6  # but no more points than this
CORE = 3.0  # Angstrom: inner shells end well before this
TAIL = 5.0  # and the densities of whole atoms are given up to here
SHOWN = 48  # points along the longest edge of the pictures
LINE = 81  # points along a bond


def faces(cell, shape):
    """Neighbours of a grid point: [(steps along the axes, area of the common Voronoi face / distance)]."""
    from scipy.spatial import Voronoi

    step = np.asarray(cell) / np.array(shape)[:, None]
    near = np.array(list(itertools.product((-2, -1, 0, 1, 2), repeat=3)))
    V = Voronoi(near @ step)
    centre = len(near) // 2
    out = []
    for (a, b), corners in zip(V.ridge_points, V.ridge_vertices):
        if centre not in (a, b) or -1 in corners:
            continue
        P = V.vertices[corners]
        other = near[b if a == centre else a]
        area = np.linalg.norm(np.cross(P[1:-1] - P[0], P[2:] - P[0]).sum(axis=0)) / 2
        out.append((other, area / np.linalg.norm(other @ step)))
    top = max(w for _, w in out)
    return [(s, w) for s, w in out if w > 1e-6 * top]


class Basins:
    """The hills of a periodic density n[i, j, k] and what flows up to each."""

    def __init__(self, density, cell):
        from scipy.sparse import csr_matrix

        n = np.asarray(density, float)
        self.shape, self.cell = n.shape, np.asarray(cell, float)
        number = np.arange(n.size, dtype=np.int32).reshape(n.shape)
        self.filled = (n > EMPTY).ravel()
        rows, cols, flux = [], [], []
        for step, w in faces(cell, n.shape):
            up = w * (np.roll(n, tuple(-step), (0, 1, 2)) - n)
            use = (up > 0) & (n > EMPTY)
            rows.append(number[use])
            cols.append(np.roll(number, tuple(-step), (0, 1, 2))[use])
            flux.append(up[use])
        rows, cols, flux = (np.concatenate(x) for x in (rows, cols, flux))
        total = np.bincount(rows, flux, n.size)
        self.up = csr_matrix((flux / total[rows], (rows, cols)), shape=(n.size, n.size))
        self.tops = np.flatnonzero((total == 0) & self.filled)

    def gather(self, x):
        """What arrives at each top when the amounts x of all points run uphill."""
        down = self.up.T.tocsr()
        v = np.where(self.filled, np.asarray(x, float).ravel(), 0.0)
        out, size = np.zeros(len(self.tops)), np.abs(v).sum() or 1.0
        for _ in range(20 * max(self.shape)):
            out += v[self.tops]
            v = down @ v
            if np.abs(v).sum() < 1e-9 * size:
                return out
        raise ValueError('The density has no clear hills.')

    def share(self, tops):
        """For every point the part of it that belongs to these tops (their places in self.tops): 0 to 1."""
        start = np.zeros(self.up.shape[0])
        start[self.tops[tops]] = 1
        w = start
        for _ in range(20 * max(self.shape)):
            new = self.up @ w + start
            if np.abs(new - w).max() < 1e-4:
                return new.reshape(self.shape)
            w = new
        raise ValueError('The density has no clear hills.')

    def owners(self, at):
        """The atom each top belongs to, and how far it lies from it (Angstrom)."""
        frac = np.stack(np.unravel_index(self.tops, self.shape), 1) / np.array(self.shape)
        shifts = np.array(list(itertools.product((-1, 0, 1), repeat=3)))
        d = np.empty((len(frac), len(at)))
        for a, s in enumerate(at.get_scaled_positions()):
            x = frac - s
            x -= np.rint(x)
            d[:, a] = np.linalg.norm((x[:, None] + shifts) @ self.cell, axis=2).min(axis=1)
        who = (d / covalent_radii[at.numbers]).argmin(axis=1)
        return who, d[np.arange(len(d)), who]


def superposition(at, shape, radial, only=None):
    """Density of free atoms at the places of the crystal, on its grid. radial: {element: (r, n(r))}; only: the atoms to include (all)."""
    from scipy.integrate import trapezoid
    from scipy.interpolate import CubicSpline

    n = np.array(shape)
    axes = [np.fft.fftfreq(m, 1 / m) for m in n[:2]] + [np.arange(n[2] // 2 + 1)]
    G = np.stack(np.meshgrid(*axes, indexing='ij'), -1) @ (2 * np.pi * np.linalg.inv(at.cell[:]).T)
    size = np.linalg.norm(G, axis=-1)
    q = np.linspace(0, size.max(), 1200)
    out = np.zeros(size.shape, complex)
    places = at.get_scaled_positions()
    only = np.arange(len(at)) if only is None else np.atleast_1d(only)
    for e in dict.fromkeys(at.symbols[only]):
        r, d = (np.asarray(x, float) for x in radial[e])
        form = np.array([trapezoid(4 * np.pi * r**2 * d * np.sinc(k * r / np.pi), r) for k in q])
        form *= (
            np.rint(form[0]) / form[0]
        )  # the number of valence electrons is whole; the sum over the radius is not quite
        phase = np.zeros(size.shape, complex)
        for i in only[at.symbols[only] == e]:
            a, b, c = (np.exp(-2j * np.pi * g * x) for g, x in zip(axes, places[i]))
            phase += a[:, None, None] * b[None, :, None] * c[None, None, :]
        out += CubicSpline(q, form)(size) * phase
    return np.fft.irfftn(out, tuple(n), axes=(0, 1, 2)) * n.prod() / at.get_volume()


def resample(a, shape):
    """A periodic field on another grid, by adding or dropping its fastest waves."""
    if a.shape == tuple(shape):
        return a
    f = np.fft.fftn(a) / a.size
    for ax, (m, q) in enumerate(zip(a.shape, shape)):
        k = min(m, q) - (min(m, q) + 1) % 2  # an odd number of waves, as many forwards as backwards
        new = np.zeros([q if i == ax else x for i, x in enumerate(f.shape)], complex)
        move = lambda x, k=k: np.r_[0 : (k + 1) // 2, x - k // 2 : x]  # noqa: E731
        put, take = [slice(None)] * 3, [slice(None)] * 3
        put[ax], take[ax] = move(q), move(m)
        new[tuple(put)] = f[tuple(take)]
        f = new
    return np.fft.ifftn(f).real * f.size


def value(field, frac):
    """A periodic field at the fractional places [k, 3]."""
    from scipy.ndimage import map_coordinates

    return map_coordinates(field, (np.asarray(frac) % 1 * np.array(field.shape)).T, order=3, mode='grid-wrap')


@functools.lru_cache(maxsize=1)
def whole_atoms():
    """{element: electrons per Angstrom of radius, all shells}, and 'r'."""
    return {k: np.array(v) for k, v in data('atoms').items()}


def placed(at, shape, radial, reach, only=None):
    """Sum of radial functions f(element, r) around the atoms, on the grid, out to `reach` (Angstrom)."""
    out = np.zeros(shape)
    size = np.array(shape)
    step = at.cell[:] / size[:, None]
    far = np.ceil(reach * np.linalg.norm(np.linalg.inv(step), axis=0)).astype(int)
    box = np.stack(np.meshgrid(*[np.arange(-m, m + 1) for m in far], indexing='ij'), -1).reshape(-1, 3)
    places = at.get_scaled_positions()
    for a in range(len(at)) if only is None else only:
        middle = np.rint(places[a] * size).astype(int)
        d = np.linalg.norm((box + middle - places[a] * size) @ step, axis=1)
        near = d < reach
        np.add.at(out, tuple((box[near] + middle).T % size[:, None]), radial(at.symbols[a], d[near]))
    return out


def whole(element, r):
    """Density of all electrons of a free atom."""
    R, x = whole_atoms()['r'], np.maximum(r, 0.01)
    return np.exp(np.interp(x, R, np.log(whole_atoms()[element] / (4 * np.pi * R**2) + 1e-12)))


def inner(element, r, radial):
    """Density of the inner shells of a free atom: what the atom has and its valence density lacks."""
    return (
        whole(element, r) - np.interp(np.maximum(r, 0.01), *radial[element])
        if element in whole_atoms()
        else 0 * r
    )


class Cloud:
    """The electrons of a finished run and the hills of their density."""

    def __init__(self, folder):
        self.at = at = S.from_dict(read_json(os.path.join(folder, 'job.json'))['structure'])
        with np.load(os.path.join(folder, 'density.npz')) as z:
            self.n = z['n'].astype(float)
            self.elf = z['elf'].astype(float) if 'elf' in z else None
            self.spin = z['spin'].astype(float) if 'spin' in z else None
            self.radial = {e: (z['r_' + e], z['n_' + e]) for e in dict.fromkeys(at.symbols)}
        self.moved = self.n - superposition(at, self.n.shape, self.radial)
        coarse = np.array(self.n.shape)
        want = np.maximum(coarse, np.ceil(at.cell.lengths() / FINE).astype(int))
        want = np.maximum(coarse, (want * min(1, (POINTS / want.prod()) ** (1 / 3))).astype(int))
        self.fine = resample(self.n, want)
        shells = placed(at, self.fine.shape, lambda e, r: inner(e, r, self.radial), CORE)
        self.basins = Basins(self.fine + shells, at.cell[:])
        self.owner, self.far = self.basins.owners(at)

    @property
    def electrons(self):
        """Valence electrons of each free atom."""
        from scipy.integrate import trapezoid

        count = {e: np.rint(trapezoid(4 * np.pi * r**2 * n, r)) for e, (r, n) in self.radial.items()}
        return np.array([count[e] for e in self.at.symbols])

    def bader(self):
        """Electrons in the space of each atom, and those on hills of the density away from every atom."""
        point = self.at.get_volume() / self.fine.size
        q = self.basins.gather(self.fine * point)
        lonely = self.far > 0.5 * covalent_radii[self.at.numbers[self.owner]]
        return np.bincount(self.owner, q, len(self.at)), float(q[lonely].sum())

    def moments(self):
        """Electrons with spin up minus those with spin down in the space of each atom: its magnetic moment in Bohr magnetons."""
        spin = resample(self.spin, self.fine.shape) * self.at.get_volume() / self.fine.size
        return np.bincount(self.owner, self.basins.gather(spin), len(self.at))

    def hirshfeld(self, atoms):
        """Electrons that these atoms gained when each point is shared in the ratio of the free atoms."""
        total = placed(self.at, self.n.shape, whole, TAIL) + 1e-12
        change = self.moved / total * self.at.get_volume() / self.n.size
        return np.array([(placed(self.at, self.n.shape, whole, TAIL, [a]) * change).sum() for a in atoms])


def alike(at):
    """For each atom the first one that symmetry turns into it."""
    d = S.spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), S.kinds(at)), symprec=1e-3)
    return np.arange(len(at)) if d is None else np.asarray(d.equivalent_atoms)


def packed(a, lengths, info):
    """A periodic field for the 3D viewer, as the grids.json of an engine."""
    n = [min(m, max(12, int(round(SHOWN * x / max(lengths))) // 2 * 2)) for m, x in zip(a.shape, lengths)]
    b = resample(a, n)
    return {
        'shape': list(b.shape),
        'min': float(b.min()),
        'max': float(b.max()),
        'data': base64.b64encode(b.astype('<f4').tobytes()).decode(),
        'info': info,
    }


def neighbours(at):
    """Atoms i, atoms j and vectors from i to j: the drawn bonds, or the nearest neighbours of a crystal without any, such as most metals."""
    found = S.bonds_of(at)
    if found is None or len(found[0]):
        return found
    reach = 2.6 * covalent_radii[at.numbers].max() + 0.5
    i, j, copy, d = close(at.positions, at.cell[:], at.pbc, reach)
    near = d < 1.05 * d.min(initial=np.inf)
    return i[near], j[near], (at.positions[j] + copy @ at.cell[:] - at.positions[i])[near]


def bonds(cloud, same, charge, metal=False, most=6):
    """Each kind of bond once, shortest first: its atoms and length, and the fields along the line from one nucleus to the other. charge: of every atom."""
    at, found = cloud.at, neighbours(cloud.at)
    if found is None:
        return []
    I, J, V = found
    use = charge[I] > charge[J] - 0.02  # from the atom that gave electrons to the one that took them
    I, J, V = I[use], J[use], V[use]
    length = np.linalg.norm(V, axis=1)
    kinds = []  # [first atom, second atom, length, bond]
    for b in np.argsort(length, kind='stable'):
        pair = sorted((int(same[I[b]]), int(same[J[b]])))
        if not any(pair == k[:2] and abs(length[b] - k[2]) < 0.02 for k in kinds):
            kinds.append([*pair, length[b], b])
    out = []
    t = np.linspace(0, 1, LINE)
    inside = slice(LINE // 7, LINE - LINE // 7)  # between the two nuclei, not in them
    for _, _, d, b in kinds[:most]:
        i, j = int(I[b]), int(J[b])
        line = at.get_scaled_positions()[i] + t[:, None] * (V[b] @ np.linalg.inv(at.cell[:]))
        fields = {'n': value(cloud.n, line), 'moved': value(cloud.moved, line)}
        shells = inner(at.symbols[i], t * d, cloud.radial) + inner(at.symbols[j], (1 - t) * d, cloud.radial)
        border = inside.start + int((fields['n'] + shells)[inside].argmin())
        if cloud.elf is not None:
            fields['elf'] = np.clip(value(cloud.elf, line), 0, 1)
        x = float(fields['elf'][border]) if 'elf' in fields else None
        kind, text = bond_kind(x, metal, abs(charge[i] - charge[j]))
        equal = (i == I) & (same[J] == same[j]) & (np.abs(length - d) < 0.02)
        out.append(
            {
                'atoms': [i, j],
                'names': [at.symbols[i], at.symbols[j]],
                'length': round(float(d), 3),
                'count': int(equal.sum()),
                'border': border,
                'kind': kind,
                'text': text,
                'r': np.round(t * d, 4).tolist(),
                **{k: np.round(f, 4).tolist() for k, f in fields.items()},
            }
        )
    return out


def bond_kind(x, metal, handed):
    """(short name, sentence) for a bond with the electron localisation x where its atoms meet. handed: charge difference of the two atoms."""
    if x is None:
        return None, ''
    if x < 0.2 and handed > 0.5:
        return (
            'Ionic',
            'Hardly any electrons are shared here: one atom has taken them, and opposite charges attract.',
        )
    if (
        metal and 0.08 < x < 0.75
    ):  # as low as 0.2 in copper, whose full d shells push the other electrons apart
        return (
            'Metallic',
            'The electrons here belong to the whole crystal. No pair is held between these two atoms.',
        )
    if x < 0.2:
        return 'Closed shells', 'The two shells only touch. No electrons are shared and none are handed over.'
    if handed > 0.5:
        return (
            'Polar covalent',
            'Electrons are shared, but unevenly: they sit nearer to one of the two atoms.',
        )
    if x > 0.7:
        return 'Covalent', 'A pair of electrons is held between the two atoms.'
    return 'Weakly covalent', 'Electrons are shared, but not held in a clear pair.'


def work_out(folder):
    c = Cloud(folder)
    at, same = c.at, alike(c.at)
    first = sorted(set(same.tolist()))
    held, lonely = c.bader()
    free, gained = c.electrons, c.hirshfeld(first)
    lengths, point = at.cell.lengths(), at.get_volume() / c.n.size
    metal = bool(((read_json(os.path.join(folder, 'results.json')) or {}).get('gap') or {}).get('metal'))
    grids = {
        'moved': packed(
            c.moved,
            lengths,
            'Electrons gained (blue) and lost (orange) against free atoms, electrons per cubic Angstrom',
        ),
        'density': packed(c.n, lengths, 'Density of the valence electrons, electrons per cubic Angstrom'),
    }
    if c.elf is not None:
        grids['elf'] = packed(np.clip(c.elf, 0, 1), lengths, 'Electron localisation, from 0 to 1')
    if c.spin is not None:
        grids['spin'] = packed(c.spin, lengths, 'Spin up minus spin down, electrons per cubic Angstrom')
        moment = c.moments()
    return {
        'grids': grids,
        'atoms': [
            {
                'atom': a,
                'element': at.symbols[a],
                'count': int((same == a).sum()),
                'free': float(free[a]),
                'bader': round(float(free[a] - held[same == a].mean()), 3) + 0.0,  # no minus zero
                'hirshfeld': round(-float(g), 3) + 0.0,
                **({'moment': round(float(moment[same == a].mean()), 3)} if c.spin is not None else {}),
            }
            for a, g in zip(first, gained)
        ],
        'same': same.tolist(),
        'moved': round(float(np.abs(c.moved).sum() * point / 2), 3),
        'between': round(lonely, 3),
        'bonds': bonds(c, same, free - held, metal),
    }


def view(folder):
    """Everything the page of a run shows about its bonds; kept in the folder, because it takes some seconds."""
    return stored(
        folder,
        'charges.json',
        [VERSION, fingerprint(os.path.join(folder, 'density.npz'))],
        lambda: work_out(folder),
    )


def _table(rows):
    return '\n'.join(','.join('' if x is None else str(x) for x in row) for row in rows)


def charge_table(folder):
    """The charge of every atom of the cell, as CSV."""
    C, at = view(folder), S.from_dict(read_json(os.path.join(folder, 'job.json'))['structure'])
    found = {a['atom']: a for a in C['atoms']}
    keys = [k for k in ('free', 'bader', 'hirshfeld', 'moment') if k in C['atoms'][0]]
    names = {
        'free': 'valence_electrons_when_free',
        'bader': 'charge_bader_e',
        'hirshfeld': 'charge_hirshfeld_e',
        'moment': 'moment_muB',
    }
    head = ['atom', 'element', 'x_A', 'y_A', 'z_A', *(names[k] for k in keys)]
    return _table(
        [head]
        + [
            [i + 1, e, *np.round(x, 5), *(found[C['same'][i]][k] for k in keys)]
            for i, (e, x) in enumerate(zip(at.symbols, at.positions))
        ]
    )


def bond_table(folder):
    """The fields along each kind of bond, one below the other, as CSV."""
    rows = [
        [
            'bond',
            'length_A',
            'per_first_atom',
            'kind',
            'way_A',
            'density_per_A3',
            'moved_per_A3',
            'localisation',
        ]
    ]
    for b in view(folder)['bonds']:
        first = ['-'.join(b['names']), b['length'], b['count'], b['kind']]
        rows += [[*first, *x] for x in zip(b['r'], b['n'], b['moved'], b.get('elf') or [None] * LINE)]
    return _table(rows)


TABLES = {'charges': charge_table, 'bonds': bond_table}


def cube(folder, field):
    """One field as the text of a Gaussian cube file, for VESTA, VMD and others: density, moved and spin in electrons per cubic bohr, elf without unit."""
    c = _cloud(folder, fingerprint(os.path.join(folder, 'density.npz')))
    a = {'density': c.n, 'moved': c.moved, 'elf': c.elf, 'spin': c.spin}.get(field)
    if a is None:
        raise ValueError('This run has no such field.')
    return cube_text(c.at, a if field == 'elf' else a * Bohr**3, comment=field)


def cube_text(at, values, origin=None, comment='volume'):
    """An array over the cell of `at` as the text of a Gaussian cube file."""
    with tempfile.TemporaryFile(
        'w+', encoding='utf-8'
    ) as f:  # ASE writes the numbers past Python, so it takes a real file
        write_cube(f, at, values, origin=origin, comment=f'{comment}, written by DFT Studio')
        f.seek(0)
        return f.read()


@functools.lru_cache(maxsize=2)
def _cloud(folder, version):
    return Cloud(folder)


def territory(folder, atom, points=52):
    """The space that belongs to one atom, for the viewer: 1 inside, 0 outside, on a box around it.

    The hills of its copies in the neighbouring cells are the same hill: a point counts for the copy it is nearest to."""
    c = _cloud(folder, fingerprint(os.path.join(folder, 'density.npz')))
    atom = int(atom)
    if not 0 <= atom < len(c.at):
        raise ValueError('There is no such atom in this crystal.')
    share = c.basins.share(np.flatnonzero(c.owner == atom))
    centre, cell = c.at.positions[atom], c.at.cell[:]
    shifts = np.array([s for s in itertools.product((-1, 0, 1), repeat=3) if any(s)]) @ cell
    size = 4.5
    for _ in range(2):  # a coarse look finds how large the box has to be
        x = np.linspace(-size, size, points)
        P = np.stack(np.meshgrid(x, x, x, indexing='ij'), -1).reshape(-1, 3)
        w = value(share, (P + centre) @ np.linalg.inv(cell))
        apart = np.linalg.norm(P[:, None] - shifts[None], axis=2).min(axis=1) - np.linalg.norm(P, axis=1)
        w = np.minimum(w, np.clip(0.5 + apart / (3 * (x[1] - x[0])), 0, 1))
        inside = np.abs(P[w > 0.5]).max(initial=1.0)
        size = min(4.5, inside + 0.4)
    w = np.clip(w, 0, 1).reshape(points, points, points)
    return {
        'shape': [points] * 3,
        'cell': (np.eye(3) * 2 * x[-1] * points / (points - 1)).tolist(),
        'origin': (centre + x[0]).tolist(),
        'periodic': False,
        'min': float(w.min()),
        'max': float(w.max()),
        'data': base64.b64encode(w.astype('<f4').tobytes()).decode(),
        'info': f'Space that belongs to this atom ({c.at.symbols[atom]})',
        'volume': round(float(share.sum() * c.at.get_volume() / share.size), 3),
    }
