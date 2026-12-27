"""Which faces does a crystal grow? The energy of every important surface, and the shape that costs the least.

The energy of a surface is what a slab costs more than the same atoms inside the crystal, for each of its two sides of area A:

    g = (E_slab - n E_bulk) / (2 A),

with E_bulk the energy of a bulk cell cut the same way, with the same k-points in the plane. n is a whole number, so both hold exactly the same
atoms and no other reference is needed. If the two sides differ, only the mean of their energies is defined.

A crystal of fixed volume has the lowest energy when every face lies at a distance from the centre proportional to its g (Wulff 1901): the body

    { x : x . n <= g(n) for all directions n }.

Faces with a high energy are cut away by their neighbours and do not appear at all."""

import itertools
import math
import os
import re
from collections import Counter

import numpy as np

from . import structures as S
from .grids import behind_surface, kgrid
from .items import item
from .symmetries import spglib

MOST = 4  # faces, unless the reader asks for more
LIMIT = 2  # largest Miller index that Studio tries by itself
THICK, EMPTY = 12.0, 12.0  # Angstrom
ATOMS = 120  # largest slab that Studio builds here
JOULE = 16.02176634  # J/m^2 in one eV/A^2
# what a run keeps about a face besides its energies
FACTS = ('hkl', 'family', 'area', 'cells', 'thickness', 'even', 'polar', 'ends')


# ---------------------------------------------------------------- the faces
def label(hkl):
    """(110), and (1 -1 0) with spaces as soon as a number is negative."""
    return '(' + (' ' if min(hkl) < 0 else '').join(str(int(x)) for x in hkl).replace('-', '−') + ')'


def symmetries(cell):
    """Of a conventional cell: its rotations, with the inversion added, and its pure translations. The rotations turn a face into others of equal
    energy; the inversion does too, because the energy of a face is the mean of its two sides."""
    turns, shifts = {tuple(np.eye(3, dtype=int).ravel())}, [np.zeros(3)]
    if spglib is not None:
        d = spglib.get_symmetry((cell.cell[:], cell.get_scaled_positions(), cell.numbers), symprec=1e-3)
        if d is not None:
            turns |= {tuple(int(x) for x in r.ravel()) for r in d['rotations']}
            shifts += [t for r, t in zip(d['rotations'], d['translations']) if np.array_equal(r, np.eye(3))]
    turns |= {tuple(-x for x in r) for r in turns}
    return np.array(sorted(turns)).reshape(-1, 3, 3), np.array(shifts)


def family(hkl, turns):
    """All Miller indices that the symmetries make from one. A plane h . x = 1 becomes h . R^-1 x = 1, and the inverses are in the set too."""
    return sorted({tuple(int(x) for x in np.array(hkl) @ r) for r in turns}, reverse=True)


def read(text):
    """Miller indices as people write them: '111 100 1-10', '(1 1 1), (1 0 0)', and with four numbers for hexagonal crystals, '10-10'."""
    text = str(text or '').replace('−', '-')
    groups = re.findall(r'\(([^)]*)\)', text) or re.split(r'[,;\s]+', text.strip())
    out = []
    for g in filter(None, (g.strip() for g in groups)):
        numbers = re.split(r'[,\s]+', g) if re.search(r'[,\s]', g) else re.findall(r'-?\d', g)
        try:
            h = [int(x) for x in numbers]
        except ValueError:
            h = []
        if len(h) == 4 and h[0] + h[1] + h[2] == 0:
            h = [h[0], h[1], h[3]]
        if len(h) != 3 or not any(h) or max(map(abs, h)) > 9:
            raise ValueError(f'"{g}" is not a face. Write three numbers for each, for example 111 100 110.')
        h = tuple(x // math.gcd(*h) for x in h)
        if h not in out:
            out.append(h)
    return out


def polar(slab):
    """Whether a slab of a compound of two elements has a positive and a negative side: its energy then grows with every layer, and such a face exists
    only when something else on it makes up for the charge. The composition fixes the charges up to a factor. None: more elements, not known."""
    kinds = sorted(set(slab.symbols))
    if len(kinds) != 2:
        return None if len(kinds) > 2 else False
    first = np.array([e == kinds[0] for e in slab.symbols])
    n = first.sum(), (~first).sum()
    q = np.where(first, 1 / n[0], -1 / n[1])
    return bool(abs(q @ slab.positions[:, 2]) > 0.02)


def planes(at, most=MOST, asked=None):
    """The faces to compute: [{'hkl', 'family', 'spacing'}].

    Unless the reader names them, those whose lattice planes lie farthest apart: they hold the most atoms for their area, break the fewest bonds and
    grow the slowest (Bravais, Friedel, Donnay and Harker). Faces that are charged although the crystal has a centre of inversion, such as (111) of
    rock salt, are left out: they do not exist as cut. More are added until the faces can close a body."""
    cell = S.conventional(at)
    turns, shifts = symmetries(cell)
    inverse = np.linalg.inv(cell.cell[:]).T  # rows: reciprocal vectors without 2 pi
    seen, out = set(), []

    def entry(h):
        group = family(h, turns)
        seen.update(group)
        best = max(group, key=lambda x: (sum(v >= 0 for v in x), x))
        # lattice points at the centres of faces or of the body lie between the planes h . x = 0 and 1 and divide their distance
        part = next(
            m for m in range(1, 49) if np.allclose(m * shifts @ best, np.rint(m * shifts @ best), atol=1e-3)
        )
        return {
            'hkl': [int(x) for x in best],
            'family': [list(x) for x in group],
            'spacing': float(1 / (part * np.linalg.norm(np.array(best) @ inverse))),
        }

    if asked:
        for h in asked:
            if h not in seen:
                out.append(entry(h))
        return out
    r = range(-LIMIT, LIMIT + 1)
    for h in itertools.product(r, r, r):
        if any(h) and math.gcd(*h) == 1 and h not in seen:
            out.append(entry(h))
    out.sort(key=lambda x: (-round(x['spacing'], 4), [-v for v in x['hkl']]))
    centre, chosen = S.inversion_centre(cell) is not None, []
    for x in out:
        if len(chosen) >= int(most) and np.linalg.matrix_rank([h for y in chosen for h in y['family']]) == 3:
            break
        if not (centre and polar(S.slab(at, x['hkl'], 1, EMPTY))):
            chosen.append(x)
    return chosen


def plan(s, p):
    """The slabs of one run and the bulk cells they are compared with. Raises ValueError with a readable text."""
    from .engines.gpaw_magnetic import spacing

    o = p.get('options') or {}
    at = S.from_dict(s)
    dk = spacing(s, p['kpts'])
    thick, empty = float(o.get('thickness') or THICK), float(o.get('vacuum') or EMPTY)
    if not 4 <= thick <= 60 or not 6 <= empty <= 40:
        raise ValueError('The slab must be 4 to 60 Å thick and the empty space 6 to 40 Å wide.')
    out = []
    for x in planes(at, o.get('most') or MOST, read(o.get('faces'))):
        try:
            bulk = S.oriented(at, x['hkl'], tilted=True)
            slab = S.slab(at, x['hkl'], thick, empty)
        except S.StructureError as e:
            raise ValueError(f'Face {label(x["hkl"])}: {e}') from e
        if len(slab) > ATOMS:
            raise ValueError(
                f'The slab for {label(x["hkl"])} has {len(slab)} atoms. Make the slabs thinner, or name the faces you need.'
            )
        k = kgrid(bulk.cell[:], dk)
        way, least = S.cuts(bulk)[0], behind_surface(bulk, k, dk)
        out.append(
            dict(
                x,
                name=label(x['hkl']),
                bulk=S.to_dict(least[0]),
                slab=S.to_dict(slab),
                kbulk=list(least[1]),
                kslab=[k[0], k[1], 1],
                cells=int(slab.info['nperiods']) * len(bulk) // len(least[0]),
                area=float(np.linalg.norm(np.cross(*slab.cell[:2]))),
                thickness=float(slab.info['thickness']),
                even=bool(way['even']),
                polar=polar(slab),
                ends=way['ends'],
            )
        )
    return out


# ---------------------------------------------------------------- the body
def body(normals, energies):
    """The body bounded by the planes x . n = g: [(which plane, corners in order)], None if the planes do not close it."""
    from scipy.spatial import HalfspaceIntersection, QhullError

    n, g = np.array(normals, float), np.array(energies, float)
    if len(n) < 4 or np.linalg.matrix_rank(n, tol=1e-6) < 3 or g.min() <= 0:
        return None
    try:
        points = HalfspaceIntersection(np.c_[n, -g], np.zeros(3)).intersections
    except QhullError:
        return None
    if not np.isfinite(points).all() or np.abs(points).max() > 1e3 * g.max():
        return None
    out, scale = [], g.max()
    for i, (u, d) in enumerate(zip(n, g)):
        corners = []
        for q in points[np.abs(points @ u - d) < 1e-6 * scale]:
            if not any(np.linalg.norm(q - c) < 1e-6 * scale for c in corners):
                corners.append(q)  # a corner where more than three planes meet comes several times
        if len(corners) < 3:
            continue
        corners = np.array(corners)
        r = corners - corners.mean(0)
        a = r[0] / np.linalg.norm(r[0])
        out.append((i, corners[np.argsort(np.arctan2(r @ np.cross(u, a), r @ a))]))
    return out


def polygon_area(P):
    fan = [np.cross(P[i] - P[0], P[i + 1] - P[0]) for i in range(1, len(P) - 1)]
    return float(np.linalg.norm(sum(fan)) / 2)


def shape(at, faces):
    """The equilibrium shape from [{'hkl', 'family', 'gamma'}]: its polygons in units of the largest distance from the centre to a corner, the share
    of the surface that every kind of face has, the mean energy, and volume and area in the same units."""
    cell = S.conventional(at)
    inverse = np.linalg.inv(cell.cell[:]).T
    normals, energies, kind, index = [], [], [], []
    for i, f in enumerate(faces):
        for h in f['family']:
            v = np.array(h) @ inverse
            normals.append(v / np.linalg.norm(v))
            energies.append(f['gamma'])
            kind.append(i)
            index.append(h)
    found = body(normals, energies)
    if not found:
        return None
    size = max(np.linalg.norm(P, axis=1).max() for _, P in found)
    areas, volume, polygons = np.zeros(len(faces)), 0.0, []
    for i, P in found:
        a = polygon_area(P)
        areas[kind[i]] += a
        volume += a * energies[i] / 3
        polygons.append(
            {
                'face': kind[i],
                'name': label(index[i]),
                'normal': np.round(normals[i], 6).tolist(),
                'corners': np.round(P / size, 6).tolist(),
            }
        )
    total = float(areas.sum())
    return {
        'polygons': polygons,
        'share': (areas / total).tolist(),
        'mean': float(sum(a * f['gamma'] for a, f in zip(areas, faces)) / total),
        'area': total / size**2,
        'volume': float(volume / size**3),
        'axes': (cell.cell[:] / np.linalg.norm(cell.cell[:], axis=1)[:, None]).round(6).tolist(),
    }


# ---------------------------------------------------------------- results
def summary(job, r):
    """What the page shows, from the energies of the run. Energies of surfaces in eV/A^2 here; the page writes J/m^2."""
    at = S.from_dict(job['structure'])
    L = [
        dict(x, gamma=(x['energy'] - x['cells'] * x['bulk_energy']) / (2 * x['area']))
        for x in r['faces']
        if x.get('energy') is not None
    ]
    if not L:
        return None
    for x in L:
        if x.get('unrelaxed') is not None:
            x['as_cut'] = (x['unrelaxed'] - x['cells'] * x['bulk_energy']) / (2 * x['area'])
    b = shape(at, L)
    for i, x in enumerate(L):
        x['share'] = b['share'][i] if b else None
    return {
        'faces': L,
        'body': b,
        'failed': [x['name'] for x in r['faces'] if x.get('failed')],
        'relaxed': any(x.get('as_cut') is not None for x in L),
        'metal': all((x.get('gap') or {}).get('metal') for x in L),
        'atom_volume': float(at.get_volume() / len(at)),
        'atom_mass': float(at.get_masses().mean()),
        'hexagonal': bool(abs(S.conventional(at).cell.cellpar()[5] - 120) < 0.01),
        # every atom holds four neighbours, as in silicon and gallium arsenide
        'directed': bool((np.bincount(S.neighbours(at)[0], minlength=len(at)) == 4).all()),
    }


def price(job, r):
    """Energy of the surface of one slab (eV/A^2, mean of its two sides) from the slab and the bulk cell cut the same way. None when the slab does not
    consist of whole cells, as with hydrogen on it."""
    bulk = (job.get('extra') or {}).get('bulk_reference')
    e = (r.get('bulk') or {}).get('energy')
    if not bulk or e is None or r.get('energy_eV') is None:
        return None
    one, all_ = (Counter(a[0] for a in s['atoms']) for s in (bulk, job['structure']))
    n = sum(all_.values()) // sum(one.values())
    if all_ != Counter({k: n * v for k, v in one.items()}):
        return None
    a, b = np.array(job['structure']['cell'])[:2]
    return float((r['energy_eV'] - n * e) / (2 * np.linalg.norm(np.cross(a, b))))


def headline(x):
    low = min(x['faces'], key=lambda f: f['gamma'])
    return f'lowest face {low["name"]}, {low["gamma"] * JOULE:.2f} J/m²'


def four(hkl):
    """The same face with the four numbers used for hexagonal crystals."""
    h, k, l_ = hkl
    return label([h, k, -h - k, l_])


def sections(job, r, extra):
    x = summary(job, r) if r.get('faces') else None
    if not x:
        return []
    extra['facets'] = x
    L, b = sorted(x['faces'], key=lambda f: f['gamma']), x['body']
    low = L[0]
    I = [
        item(
            'Lowest surface energy',
            low['gamma'] * JOULE,
            'J/m^2',
            f'Face {low["name"]}. The crystal splits most easily along it: a cut makes two such faces',
            'surface_energy',
        )
    ]
    if b:
        most = max(x['faces'], key=lambda f: f['share'])
        I += [
            item(
                'Largest face of the shape',
                most['name'],
                '',
                f'{100 * most["share"]:.0f} % of the surface of a crystal in equilibrium',
            ),
            item('Mean surface energy', b['mean'] * JOULE, 'J/m^2', 'Over the whole shape'),
        ]
    what = 'Work function' if x['metal'] else 'Ionisation potential'
    out = [f for f in L if f.get('takes') is not None]
    if out:
        w = min(out, key=lambda f: f['takes'])
        apart = max(f['takes'] for f in out) - w['takes']
        I.append(
            item(
                f'Lowest {what.lower()}',
                w['takes'],
                'eV',
                f'Face {w["name"]}. Electrons leave the crystal most easily here'
                + (f'; the faces differ by {apart:.2f} eV' if len(out) > 1 else ''),
            )
        )
    rows = [
        [
            f['name'],
            *([four(f['hkl'])] if x['hexagonal'] else []),
            f'{f["gamma"] * JOULE:.3f}',
            f'{1000 * f["gamma"]:.1f}',
            *(['' if f.get('as_cut') is None else f'{f["as_cut"] * JOULE:.3f}'] if x['relaxed'] else []),
            *([f'{100 * f["share"]:.0f}'] if b else []),
            '' if f.get('takes') is None else f'{f["takes"]:.2f}',
            ' and '.join(dict.fromkeys(f['ends'])),
        ]
        for f in L
    ]
    return [
        {
            'id': 'facets',
            'title': 'Faces and shape',
            'items': I,
            'table': {
                'cols': [
                    'Face',
                    *(['Four indices'] if x['hexagonal'] else []),
                    'Energy (J/m²)',
                    'Energy (meV/Å²)',
                    *(['As cut (J/m²)'] if x['relaxed'] else []),
                    *(['Share of the shape (%)'] if b else []),
                    f'{what} (eV)',
                    'Ends with',
                ],
                'rows': rows,
            },
            'note': 'In vacuum and at zero temperature. Atoms that settle on a surface change its energy and with it the shape.',
        }
    ]


def trust(extra, add):
    x = extra.get('facets')
    if not x:
        return
    L = x['faces']
    odd = [f['name'] for f in L if not f['even']]
    if odd:
        add(
            'warn',
            'Faces with two different sides',
            f'{", ".join(odd)}: no cut gives this crystal two equal sides there, so the energy is the mean of both, and the shape treats them as equal. '
            'Such faces often carry charge; real ones lower their energy by rebuilding, by losing atoms or by catching some from the air.',
        )
    if x.get('directed'):
        add(
            'warn',
            'Faces that rebuild',
            'On crystals like this one, silicon among them, the outer atoms pair up or regroup in patterns wider than the cell that was computed. That lowers '
            'every face by a different amount, so the real shape can differ a lot from this one.',
        )
    if not x['relaxed']:
        add(
            'info',
            'Atoms as cut',
            'The atoms stayed where they are inside the crystal. Letting them move lowers the energies: little in close-packed metals, much in oxides.',
            {'label': 'Let the atoms move', 'params': {'options': {'relax': True}}},
        )
    rough = [f'{f["name"]} ({f["fmax"]:.2f} eV/Å)' for f in L if x['relaxed'] and (f.get('fmax') or 0) > 0.1]
    if rough:
        add(
            'warn',
            'Atoms at rest',
            f'Forces are left on: {", ".join(rough)}. These faces lie lower than computed.',
        )
    if any(f['gamma'] <= 0 for f in L):
        add(
            'warn',
            'Energy below zero',
            'The crystal would gain by splitting along this face, which cannot be: use thicker slabs, more k-points or relax the cell first.',
        )
    elif not x['body']:
        add('info', 'No shape', 'These faces alone do not close a body: compute more of them.')
    if x['failed']:
        add('warn', 'Missing faces', f'Not converged and therefore left out: {", ".join(x["failed"])}.')
    add(
        'info',
        'Only the faces that were computed',
        'A face that is missing here could cut off corners and edges of the shape. Repeat with more faces to see whether it changes.',
    )


def tables(row, T, extra):
    x = extra.get('facets')
    if x:
        T['faces'] = '\n'.join(
            [
                'h,k,l,surface_energy_J_per_m2,as_cut_J_per_m2,share_of_surface,energy_to_take_an_electron_out_eV,two_equal_sides,slab_atoms'
            ]
            + [
                row(
                    *f['hkl'],
                    f['gamma'] * JOULE,
                    None if f.get('as_cut') is None else f['as_cut'] * JOULE,
                    f['share'],
                    f.get('takes'),
                    int(f['even']),
                    len(f['symbols']),
                )
                for f in x['faces']
            ]
        )


def block(at, wide=13.0):
    """A square piece of a slab, about `wide` A across, without the cell and its empty space: what the viewer shows."""
    from ase import Atoms

    a, b = at.cell[0], at.cell[1]
    high = np.linalg.norm(np.cross(a, b))
    n = [math.ceil(wide * np.linalg.norm(v) / high) + 1 for v in (b, a)]
    big = at.repeat((2 * n[0] + 1, 2 * n[1] + 1, 1))
    middle = (n[0] + 0.5) * a + (n[1] + 0.5) * b
    # the sides of the square follow the first edge of the cell; a little off the atoms, so that no row is cut in two
    u = a / np.linalg.norm(a)
    v = np.cross([0, 0, 1], u)
    d = big.positions - middle
    keep = np.all([np.abs(d @ w + 0.013) < wide / 2 for w in (u, v)], axis=0)
    return Atoms(
        big.symbols[keep],
        positions=(d @ np.array([u, v, [0, 0, 1]]).T)[keep],
        cell=[wide, wide, at.cell[2, 2]],
        pbc=False,
    )


def face(folder, n):
    """One slab of a run for the 3D viewer, as a square piece, and how much the distances between its outer layers changed (per cent)."""
    from ase import Atoms

    from .files import read_json

    job = read_json(os.path.join(folder, 'job.json'))
    x = summary(job, read_json(os.path.join(folder, 'results.json')))['faces'][n]
    at = Atoms(x['symbols'], positions=x['positions'], cell=x['cell'], pbc=True)
    out = {'view': {**S.view(block(at)), 'nocell': True}}
    if x.get('as_cut') is not None:
        first = next(
            S.from_dict(y['slab']) for y in plan(job['structure'], job['params']) if y['name'] == x['name']
        )
        z, new = first.positions[:, 2], at.positions[:, 2]
        order = np.argsort(-z)
        layers = np.split(order, np.flatnonzero(-np.diff(z[order]) > 0.25) + 1)
        d = [[v[a].mean() - v[b].mean() for a, b in zip(layers, layers[1:])] for v in (z, new)]
        out['moves'] = [100 * (b / a - 1) for a, b in zip(*d)][: min(4, len(layers) // 2)]
    return out
