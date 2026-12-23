"""Ribbons: a single layer cut to a strip, with hydrogen on the bonds that the cut leaves open, and what a DFT run of it says.

edges.py reads the states of an edge from a model of the inside, where every atom stays where it was. Here the strip itself is calculated: the atoms at
its edges move, hydrogen saturates them, and their electrons may order magnetically. That gives the price of an edge, its moments and the true gap.

A ribbon runs along x, its width along y, and the normal of the layer along z. Lengths in A, energies in eV."""

import math

import numpy as np
from ase import Atoms
from ase.data import covalent_radii
from ase.neighborlist import neighbor_list

from . import advisor, edges, magnetism
from . import structures as S

MOST = 300  # atoms
RIM = 0.5  # A: atoms this close to the outermost one count as the edge
MOMENT = 0.05  # Bohr magnetons: a smaller moment on every edge atom counts as none
CLOSE = 1.3  # A: hydrogen atoms nearer to each other than this would form a molecule
SMALL = 1e-3  # eV per edge atom: below it two arrangements of the moments cannot be told apart


# ---------------------------------------------------------------- building one
def build(at, plane, rows, where=0, vacuum=10.0, cap=True):
    """A strip of `rows` lattice rows of a single layer; the edge stands on the line with these Miller indices of the conventional cell.

    where: which of the gaps between atomic lines to cut through, 0 = the widest. cap: hydrogen on every bond that the cut opens. info of the result:
    name (zigzag, armchair or empty), period, width (between the outermost atoms of the layer), rows, hydrogen, rims (elements of the two edges),
    cuts (the possible values of `where`: elements on either side and width)."""
    flat = S.vacuum_axis(at)
    if flat is None:
        raise S.StructureError(
            'A ribbon is cut out of a single layer. Take one layer out of this crystal first.'
        )
    rows = int(rows)
    if rows < 1:
        raise S.StructureError('A ribbon needs at least one row.')
    h = edges.indices(at, plane, flat)
    M = edges.short(at.cell[:], edges.cell_along(h, flat), flat)
    cell = M @ at.cell[:]
    back = np.linalg.inv(cell)
    x = at.positions @ back
    x[:, 1] = _together(x[:, 1])
    gaps = edges.planes(x[:, 2])
    if not 0 <= where < len(gaps):
        raise S.StructureError(f'Different cuts along this line: {len(gaps)}, numbered from 0.')
    x[:, 2] = (x[:, 2] - gaps[where][0]) % 1.0
    # axes: along the edge, across the ribbon, normal to the layer
    along = cell[0] / np.linalg.norm(cell[0])
    across = np.cross(cell[1], along)
    across *= np.sign(across @ cell[2]) / np.linalg.norm(across)
    axes = np.array([along, across, np.cross(along, across)])
    period, step = float(np.linalg.norm(cell[0])), float(cell[2] @ across)
    symbols, places, cut = [], [], 0
    bonds = _bonds(at, x @ cell)
    hydrogen = []
    for r in range(rows):
        for a, e in enumerate(at.get_chemical_symbols()):
            place = x[a] @ cell + r * cell[2]
            symbols.append(e)
            places.append(axes @ place)
            for d in bonds[a]:
                if not 0 <= math.floor(x[a, 2] + r + (d @ back)[2] + 1e-6) < rows:
                    cut += 1
                    if cap:
                        length = covalent_radii[at.numbers[a]] + covalent_radii[1]
                        hydrogen.append(axes @ (place + d / np.linalg.norm(d) * length))
    if len(symbols) + len(hydrogen) > MOST:
        raise S.StructureError(f'This ribbon has {len(symbols) + len(hydrogen)} atoms. Make it narrower.')
    X = np.array(places)
    width = float(np.ptp(X[:, 1]))
    low, high = (sorted({symbols[i] for i in side}) for side in rim_atoms(symbols, X))
    everything = np.array(places + hydrogen)
    size = np.ptp(everything, axis=0)[1:] + vacuum
    everything[:, 1:] += size / 2 - (everything[:, 1:].min(axis=0) + everything[:, 1:].max(axis=0)) / 2
    out = Atoms(symbols + ['H'] * len(hydrogen), positions=everything, cell=[period, *size], pbc=True)
    out.wrap()
    near = _closest(out, 'H')
    if near < CLOSE:
        raise S.StructureError(
            f'With hydrogen on every cut bond, two hydrogen atoms of this edge would sit only {near:.2f} A apart. Leave the hydrogen out, or cut elsewhere.'
        )
    out.info.update(
        name=edges.honeycomb_edge(at, flat, h),
        plane=[int(v) for v in plane],
        period=period,
        width=width,
        rows=rows,
        step=step,
        hydrogen=len(hydrogen),
        cut_bonds=cut,
        rims=[', '.join(low), ', '.join(high)],
        where=int(where),
        cuts=_sides(at, x, gaps, where, step),
    )
    return out


def row_width(at, plane):
    """How much one row more widens a ribbon with this edge (A)."""
    flat = S.vacuum_axis(at)
    cell = edges.cell_along(edges.indices(at, plane, flat), flat) @ at.cell[:]
    along = cell[0] / np.linalg.norm(cell[0])
    across = np.cross(cell[1], along)
    return float(abs(cell[2] @ across) / np.linalg.norm(across))


def _together(z):
    """Fractions along the normal of a layer, moved so that the layer is not split by the end of the cell."""
    z = z % 1.0
    o = np.sort(z)
    gap = np.diff(np.r_[o, o[0] + 1])
    i = int(np.argmax(gap))
    return (z - (o[i] + gap[i] / 2)) % 1.0


def _bonds(at, positions):
    """For every atom of a layer the vectors of its bonds, with the atoms at these positions."""
    copy = Atoms(at.numbers, positions=positions, cell=at.cell, pbc=True)
    out = [[] for _ in at]
    i, _, vectors = S.neighbours(copy)
    for a, d in zip(i, vectors):
        out[a].append(d)
    return out


def _closest(at, element):
    """The smallest distance between two atoms of an element, periodic copies included."""
    some = at[[e == element for e in at.get_chemical_symbols()]]
    if not len(some):
        return math.inf
    d = neighbor_list('d', some, CLOSE)
    return float(d.min()) if len(d) else math.inf


def _sides(at, x, gaps, where, step):
    """What lies on either side of each possible cut: [{below, above, width}], in the order of `gaps`."""
    e = np.array(at.get_chemical_symbols())
    t = (x[:, 2] + gaps[where][0]) % 1.0
    out = []
    for place, width in gaps:
        d = (t - place) % 1.0
        above, below = d < d.min() + 1e-3, d > d.max() - 1e-3
        out.append(
            {
                'below': '/'.join(sorted(set(e[below]))),
                'above': '/'.join(sorted(set(e[above]))),
                'width': width * step,
            }
        )
    return out


def rim_atoms(symbols, positions):
    """Indices of the atoms at the lower and at the upper edge of a ribbon across y, without the hydrogen that caps them."""
    y = np.asarray(positions, float)[:, 1]
    own = np.array([e != 'H' for e in symbols])
    if not own.any():
        own[:] = True
    lo, hi = y[own].min(), y[own].max()
    return [np.flatnonzero(own & m).tolist() for m in (y < lo + RIM, y > hi - RIM)]


def ribbon(at, plane, rows, where=0, vacuum=10.0, cap=True, dk=0.15):
    """-> (ribbon, extra of the job, k-points): everything a run of the goal 'ribbon' needs. dk: distance between k-points along the edge, 1/A."""
    r = build(at, plane, rows, where, vacuum, cap)
    return (
        r,
        {'layer': S.to_dict(at), 'info': dict(r.info)},
        advisor.kgrid(r.cell[:], dk, (1, 2)),
    )


def start_moments(s, info=None):
    """Starting moments for edges that point against each other: up on the lower edge, down on the upper one, 0 elsewhere."""
    symbols = [a[0] for a in s['atoms']]
    X = S.from_dict(s).positions
    out = [0.0] * len(symbols)
    for side, sign in zip(rim_atoms(symbols, X), (1, -1)):
        for i in side:
            out[i] = sign * float(magnetism.MOMENT.get(symbols[i]) or 1.0)
    return out


# ---------------------------------------------------------------- reading a run
def view(job, r):
    """Everything the page of a ribbon shows, or None before the first arrangement of the moments is known.

    price: energy of the edges per length (eV/A), the mean of both, against the endless layer and hydrogen gas. orders: the arrangements of the edge
    moments with their energy above the lowest one, per edge atom. bands: energies from the highest filled state (from the Fermi level in a metal)."""
    x, info = r.get('ribbon') or {}, (job.get('extra') or {}).get('info') or {}
    runs = [v for v in x.get('runs') or [] if 'energy' in v]
    if not runs or not info:
        return None
    ref = x['reference']
    low, high = x.get('rims') or rim_atoms(
        [a[0] for a in job['structure']['atoms']], S.from_dict(job['structure']).positions
    )
    n = len(low) + len(high)
    best = min(runs, key=lambda v: v['energy'])
    out = {k: info[k] for k in ('name', 'plane', 'rows', 'width', 'period', 'hydrogen', 'cut_bonds', 'rims')}
    price = best['energy'] - info['rows'] * ref['layer'] - info['hydrogen'] / 2 * ref.get('H2', 0.0)
    out['price'] = price / (2 * info['period'])
    out['layer_gap'] = ref['gap']['gap']
    out['orders'] = [
        {
            'order': v['order'],
            'above': 1000 * (v['energy'] - best['energy']) / n,
            'gap': v['gap']['gap'],
            **_edge_moments(v, low, high),
        }
        for v in runs
    ]
    out['failed'] = [v['order'] for v in x['runs'] if 'failed' in v]
    out['order'] = best['order']
    ground = next(v for v in out['orders'] if v['order'] == best['order'])
    out['magnetic'] = ground['size'] > MOMENT
    if out['magnetic']:
        # a start with parallel or opposite edges may end in the other one, so the moments themselves decide
        out['order'] = 'parallel' if ground['lower'] * ground['upper'] > 0 else 'opposite'
        y = np.array(r['positions'])[:, 1] if r.get('positions') else None
        if y is not None:
            m, own = np.array(best['moments']), np.array([e != 'H' for e in r['symbols']])
            o = np.argsort(y[own])
            out['profile'] = {
                'y': np.round(y[own][o] - y[own].min(), 4).tolist(),
                'm': np.round(m[own][o], 4).tolist(),
                'symbols': np.array(r['symbols'])[own][o].tolist(),
            }
    if x.get('bands'):
        out.update(_bands_of(x['bands'], r))
    return out


def _edge_moments(run, low, high):
    m = run.get('moments')
    if not m:
        return {'lower': 0.0, 'upper': 0.0, 'size': 0.0}
    a, b = (float(np.mean([m[i] for i in side])) for side in (low, high))
    out = {'lower': a, 'upper': b, 'size': (abs(a) + abs(b)) / 2}
    if run.get('halves'):
        out['edge'] = float(np.mean(np.abs(run['halves'])))
    return out


def _bands_of(b, r):
    """Bands from the highest filled state on, the steps of the conductance, and where the states next to the gap live."""
    e, low, high = (np.array(b[k], float) for k in ('e', 'low', 'high'))  # [spin, k, band]
    g = r['gap_path']
    top = b['fermi'] if g['metal'] else g['vbm']
    e = e - top
    loop = np.concatenate([e, e[:, -2::-1]], axis=1)  # once around the zone: energies at k and -k are equal
    E = np.linspace(-1.5, max(1.5, g['gap'] + 1.5), 600)
    spins = len(e)
    n = sum(edges.channels(v, E) for v in loop) * (3 - spins)
    out = {
        'gap': g['gap'],
        'metal': g['metal'],
        'spins': spins,
        'bands': {
            'x': b['x'],
            'e': np.round(e, 4).tolist(),
            'low': b['low'],
            'high': b['high'],
        },
        'channels': {'E': np.round(E, 4).tolist(), 'n': n.tolist()},
    }
    if not g['metal']:
        filled = np.where(e < 1e-6, e, -np.inf)
        empty = np.where(e > 1e-6, e, np.inf)
        both = low + high
        out['at_edge'] = {
            'filled': float(both[np.unravel_index(np.argmax(filled), e.shape)]),
            'empty': float(both[np.unravel_index(np.argmin(empty), e.shape)]),
        }
    return out


ORDERS = {
    'opposite': 'the two edges point opposite ways',
    'parallel': 'the two edges point the same way',
    'none': 'no moments',
    'spins': 'the moments the run started from',
}


def title(x):
    """'Zigzag ribbon, 8 rows'."""
    name = x['name'].capitalize() if x['name'] else f'({edges._miller(x["plane"])})'
    return f'{name} ribbon, {x["rows"]} rows'


def sections(job, r, extra):
    from .analysis import item

    if job['goal'] != 'ribbon':
        return []
    x = extra['ribbon'] = view(job, r)
    if not x:
        extra.pop('ribbon')
        return []
    same = x['rims'][0] == x['rims'][1]
    I = [
        item(
            'Price of an edge',
            x['price'],
            'eV/A',
            ('' if same else 'Mean of the two edges, which differ. ')
            + 'Against the endless layer'
            + (' and hydrogen gas' if x['hydrogen'] else ', with open bonds'),
        )
    ]
    others = [v for v in x['orders'] if v['order'] in ('opposite', 'parallel', 'none')]
    if x['magnetic']:
        ground = min(x['orders'], key=lambda v: v['above'])
        I.append(item('Magnetic edges', ORDERS[x['order']], '', 'The arrangement of lowest energy'))
        I.append(
            item(
                'Moment of an edge',
                ground['edge'],
                'muB',
                f'All spins of one half of the ribbon, for every {x["period"]:.2f} A of its length',
            )
            if 'edge' in ground
            else item(
                'Moment of an edge atom',
                ground['size'],
                'muB',
                'Inside a small sphere around the atom, which holds only a part of it',
            )
        )
        for v in others:
            if v['above'] > 0 and (v['order'] == 'none' or v['size'] > MOMENT):
                I.append(
                    item(
                        {
                            'none': 'Without moments',
                            'parallel': 'Parallel edges',
                            'opposite': 'Opposite edges',
                        }[v['order']],
                        v['above'],
                        'meV',
                        'Energy above the lowest arrangement, per edge atom',
                    )
                )
    elif len(others) > 1:
        I.append(item('Magnetic edges', 'no', '', 'The moments vanished, whichever way they started'))
    if 'gap' in x:
        if x['metal']:
            I.append(item('Gap', 'none', '', 'The ribbon conducts'))
        else:
            where = x['at_edge']
            told = [
                word
                for word, v in (('highest filled', where['filled']), ('lowest empty', where['empty']))
                if v > 0.6
            ]
            I.append(
                item(
                    'Gap',
                    x['gap'],
                    'eV',
                    f'The endless layer has {x["layer_gap"]:.2f} eV. '
                    + (
                        f'The {" and the ".join(told)} state live{"s" if len(told) == 1 else ""} at the edges'
                        if told
                        else 'The states next to it are spread over the ribbon'
                    ),
                )
            )
    return [{'id': 'ribbon', 'title': title(x), 'items': I}]


def headline(x):
    """The answer in a few words, for lists."""
    gap = '' if 'gap' not in x else ', no gap' if x['metal'] else f', gap {x["gap"]:.2f} eV'
    if x['magnetic']:
        return f'{"opposite" if x["order"] == "opposite" else "parallel"} edge moments{gap}'
    return f'edge {x["price"]:.3f} eV/A{gap}'


def trust(job, r, extra, add):
    x = extra.get('ribbon')
    if not x:
        return
    o = (job.get('params') or {}).get('options') or {}
    if x['failed']:
        add(
            'warn',
            'Not every arrangement was found',
            f'The electrons did not settle with {" and ".join(ORDERS[k] for k in x["failed"])}. One that is missing could be the lowest.',
        )
    if x['magnetic']:
        near = sorted(v['above'] for v in x['orders'] if v['size'] > MOMENT)
        if len(near) > 1 and near[1] < 1000 * SMALL:
            add(
                'info',
                'Both arrangements are nearly equal',
                f'They differ by {near[1]:.2f} meV per edge atom, about the error of such a run. The two edges hardly feel each other at this width.',
            )
        add(
            'info',
            'Order at a temperature above zero',
            'A single line of moments cannot stay in order over its whole length once it is warm. The arrangement shown holds over short stretches only.',
        )
    if not o.get('edge_moments') and not job['params'].get('spin'):
        add(
            'info',
            'Magnetism was not tried',
            'The electrons were kept in pairs. Zigzag edges of graphene and edges with open bonds are often magnetic: switch on "Magnetic edges" to find out.',
        )
    if o.get('relax', True) is False:
        add('warn', 'Atoms at their old places', 'The edges were not relaxed, so their energy is too high.')
    elif r.get('relaxed') is False:
        add('warn', 'Relaxation not finished', 'The largest force is still above the target.')
    if x['rims'][0] != x['rims'][1]:
        add(
            'info',
            'The two edges differ',
            f'One ends in {x["rims"][0]}, the other in {x["rims"][1]}. Charge may flow between them, so gap and levels keep changing with the width.',
        )


def tables(row, T, extra):
    x = extra.get('ribbon')
    if not x or 'bands' not in x:
        return
    b = x['bands']
    for s, name in enumerate(('up', 'down') if x['spins'] == 2 else ('',)):
        n = len(b['e'][s][0])
        head = [f'{a}{i + 1}' for i in range(n) for a in ('band', 'low', 'high')]
        T['ribbon_bands' + ('_' + name if name else '')] = '\n'.join(
            [row('k_per_A', *head)]
            + [
                row(k, *[v for t in zip(*c) for v in t])
                for k, *c in zip(b['x'], b['e'][s], b['low'][s], b['high'][s])
            ]
        )
    T['ribbon_conductance'] = '\n'.join(
        ['energy_eV,conductance_e2_per_h']
        + [row(a, v) for a, v in zip(x['channels']['E'], x['channels']['n'])]
    )
    if x.get('profile'):
        T['edge_moments'] = '\n'.join(
            ['across_A,element,moment_muB']
            + [row(*v) for v in zip(x['profile']['y'], x['profile']['symbols'], x['profile']['m'])]
        )
