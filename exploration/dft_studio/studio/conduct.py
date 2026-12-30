"""How well the vibrations of a crystal carry heat. engines/gpaw_conduct.py plans the forces, engines/heat_flow.py finds the collisions, and this file
says what follows: the conductivity along every direction, what small grains do to it, which vibrations carry the heat and how long they live."""

import functools
import math

import numpy as np

from . import heat
from . import structures as S
from .engines.heat_flow import conductivity, limit, usable
from .items import item
from .symmetries import spglib

HBAR = 0.6582119569  # meV ps
KICK = 0.03  # Angstrom: how far every atom of a shaken crystal moves
MINUTES = 60  # for the collisions, when nothing else is asked for
GRAINS = 10 ** np.linspace(0, 7, 141)  # nm
ROUGH = 0.2  # relative error above which a temperature counts as not known
BLURRED = 0.1  # share of the heat that may be carried by vibrations that hardly get to the next atom


# ---------------------------------------------------------------- before the run
def free(at):
    """Whether symmetry leaves atoms free to move."""
    return heat.free(at)[0]


def shells(at, most=8.0):
    """Distances (A) between atoms, shortest first, those within 0.1 A together."""
    from ase.neighborlist import neighbor_list

    out = []
    for d in np.sort(neighbor_list('d', at, most)):
        if not out or d > out[-1] + 0.1:
            out.append(float(d))
    return out


def reach(at, shell=3):
    """How far apart atoms may be that take part in one collision: to the third shell of neighbours, between 4 and 6 A."""
    L = [d for d in shells(at) if d < 6]
    far = L[min(shell, len(L)) - 1] if L else 5.0
    return round(min(6.0, max(4.0, far + 0.1)), 2)


def close_triples(at, far):
    """Sets of three atoms, the first of them in the cell, of which no two are farther apart than this. An atom may stand in one of them twice."""
    from ase.neighborlist import neighbor_list

    i, d = neighbor_list('iD', at, far)
    count = 0
    for a in range(len(at)):
        around = np.vstack([np.zeros((1, 3)), d[i == a]])
        count += int((np.linalg.norm(around[:, None] - around[None], axis=2) < far).sum())
    return count


def widths(at):
    """Distances between opposite faces of the cell, A."""
    return 1 / np.linalg.norm(np.linalg.inv(at.cell[:]), axis=0)


def smallest(at, supercell, far):
    """Repeats of the cell in which no atom is within reach of an atom and its copy at once, but not more than for the vibrations."""
    need = np.ceil(2 * far / widths(at) - 1e-3).astype(int)
    return [int(min(n, m)) for n, m in zip(supercell, np.maximum(need, 1), strict=True)]


def silent(at, supercell):
    """Whether an inversion takes every atom of the larger crystal to itself or a copy of itself. Pushing atoms one way and the opposite way is then the
    same, and no force shows how vibrations collide. So it is with one atom in a cell that is repeated twice along each direction."""
    x = at.repeat([int(n) for n in supercell]).get_scaled_positions()
    twice = 2 * (x - x[0])
    return bool(np.abs(twice - np.rint(twice)).max() < 1e-4)


def unknowns(at, supercell, far):
    """How many numbers fix the forces between two and three atoms when all symmetries are used; None without the package symfc."""
    return _unknowns(S.key(at), tuple(supercell), far)


@functools.lru_cache(maxsize=256)
def _unknowns(crystal, supercell, far):
    try:
        from symfc import Symfc
        from symfc.utils.utils import SymfcAtoms
    except ImportError:
        return None
    big = S.of_key(crystal).repeat(supercell)
    x = Symfc(
        SymfcAtoms(cell=big.cell[:], scaled_positions=big.get_scaled_positions(), numbers=big.numbers),
        cutoff={3: far},
    )
    orders = (2,) if silent(big, (1, 1, 1)) else (2, 3)  # symfc stops where there is nothing of an order
    for n in orders:
        x.compute_basis_set(n)
    return int(sum(x.basis_set[n].basis_set.shape[1] for n in orders))


def snapshots(at, supercell, far):
    """How many shaken crystals are needed: together they give four times as many forces as there are unknown numbers. At least eight: with four, an
    error of 1 meV/A in the forces costs 13 % of the conductivity of silicon, with eight 3 %."""
    unknown = unknowns(at, supercell, far)
    if unknown is None:
        return 20
    return max(8, math.ceil(4 * unknown / (3 * len(at) * math.prod(supercell))))


# ---------------------------------------------------------------- directions
def turning_axes(at):
    """Directions around which a turn by 60, 90 or 120 degrees leaves the crystal as it is: none, one, or (in cubic crystals) several."""
    d = spglib and spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-3)
    out = []
    for R in d['rotations'] if d else []:
        C = at.cell[:].T @ R @ np.linalg.inv(at.cell[:].T)
        C = C * round(np.linalg.det(C))
        if -0.5 < np.trace(C) < 2.5:
            w, v = np.linalg.eig(C)
            n = np.real(v[:, np.argmin(np.abs(w - 1))])
            if all(abs(n @ m) < 0.99 for m in out):
                out.append(n / np.linalg.norm(n))
    return out


def directions(at, K, room=0):
    """[(name, conductivity at every temperature, weights of x, y, z)] for the directions that symmetry sets apart. K[temperature]: xx yy zz yz xz xy.
    room: number of the temperature whose main axes count in a crystal of low symmetry."""
    full = np.array([[[k[0], k[5], k[4]], [k[5], k[1], k[3]], [k[4], k[3], k[2]]] for k in np.asarray(K)])
    trace = np.trace(full, axis1=1, axis2=2)
    axes = turning_axes(at)
    if len(axes) > 1:
        return [('', trace / 3, np.ones(3) / 3)]
    if axes:
        n = axes[0]
        along = np.einsum('i,tij,j->t', n, full, n)
        return [('across c', (trace - along) / 2, (1 - n**2) / 2), ('along c', along, n**2)]
    out = []
    cell = at.cell[:] / at.cell.lengths()[:, None]
    for n in np.linalg.eigh(full[room])[1].T:
        n = n * (1 if n[np.argmax(np.abs(n))] > 0 else -1)
        edge = [i for i in range(3) if abs(cell[i] @ n) > 0.999]
        name = 'abc'[edge[0]] if edge else '(' + ' '.join(f'{v:.2f}' for v in n) + ')'
        out.append((f'along {name}', np.einsum('i,tij,j->t', n, full, n), n**2))
    return sorted(out, key=lambda x: x[0])


# ---------------------------------------------------------------- after the run
def summary(job, r):
    """What the page shows, from results.json and conduct.json (merged by engines/gpaw.py)."""
    x = r['conduct']
    out = {k: x.get(k) for k in ('displacements', 'shaken', 'reach', 'rested', 'slowest_meV')}
    out['snapshots'] = x['snapshots']
    if x.get('lost'):
        return dict(out, lost=True)
    if not x.get('modes'):
        return out
    at = S.from_dict(job['structure'])
    T, room = x['T'], x['T'].index(300)
    kappa = conductivity(x['simple'], x['ratio'])
    best, error = limit(x['meshes'], kappa)
    m = {k: np.array(v) for k, v in x['modes'].items()}
    split = np.array(x['halves']) if x.get('halves') else None
    on_mesh, last = kappa[-1], np.array(x['simple'][-1])
    ways = []
    for name, k, w in directions(at, best, room):
        noise = None if split is None else float(abs(np.subtract(*(split @ w))) / (split @ w).sum())
        missed = None if error is None else (error[:, :3] @ w) / k
        found = on_mesh[room][:3] * m['share'] @ w  # W/(m K) of every vibration of the mesh
        e, path, part = _long_waves(m, found, k[room])
        ways.append(
            {
                'name': name,
                'kappa': k.tolist(),
                'simple': (k * (last[:, :3] @ w) / (on_mesh[:, :3] @ w)).tolist(),
                'missed': None if missed is None else missed.tolist(),
                'noise': noise,  # two halves differ by twice the error of the whole
                'grains': (part / (1 + path / GRAINS[:, None])).sum(axis=1).tolist(),
                'half': _half(path, part),
                'blurred': float(part[path < shells(at)[0] / 10].sum() / part.sum()),
                'spectrum': _spectrum(e, part),
            }
        )
    known = [
        t for i, t in enumerate(T) if all(w['missed'] is not None and w['missed'][i] < ROUGH for w in ways)
    ]
    n = 3 * len(at)
    first = [i for i in range(n) if m['e_meV'][i] > 0.2]  # the first momentum of the mesh is zero
    return dict(
        out,
        T=T,
        ways=ways,
        known=min(known, default=None),
        grains=GRAINS.tolist(),
        meshes=x['meshes'],
        exact=sum(map(usable, x['ratio'])),
        failed=sum(not usable(v) for v in x['ratio']),
        fit=x['fit'],
        minutes=x['seconds'] / 60,
        modes=_thinned(m, 1500),
        zero=[
            {'e': float(m['e_meV'][i]), 'warm': _life(m['time_ps'][i]), 'cold': _life(m['cold_ps'][i])}
            for i in first
        ],
    )


def _long_waves(m, part, whole, pieces=100):
    """Energies, ways and shares of all vibrations, with the waves that are too long for the mesh.

    The mesh holds none with momenta in the cell around zero, a ball of 0.62 steps. There the energy falls with the momentum, the way grows with its
    inverse square, and every piece of momentum carries the same heat (see heat_flow.limit)."""
    e, path = m['e_meV'], m['path_nm']
    left = whole - part.sum()
    first = (e > 0.05) & (e < 1.6 * e[e > 0.05].min())
    if left <= 0 or not part[first].sum() > 0:
        return e, path, part * whole / part.sum()
    e0, way = (np.average(v[first], weights=part[first]) for v in (e, path))
    u = 0.62 * (np.arange(pieces) + 0.5) / pieces
    return (
        np.concatenate([e, e0 * u]),
        np.concatenate([path, way / u**2]),
        np.concatenate([part, np.full(pieces, left / pieces)]),
    )


def _life(t):
    return float(t) or None  # ps; None: never collides


def _half(path, part):
    """The way (nm) that splits the heat in two halves: one carried by vibrations that travel less far, one by those that travel farther."""
    order = np.argsort(path)
    return float(path[order][np.searchsorted(np.cumsum(part[order]), part.sum() / 2)])


def _spectrum(e, part, bins=90):
    """How much of the conductivity comes from vibrations of each energy, W/(m K) per meV."""
    from scipy.ndimage import gaussian_filter1d

    pull, at = np.histogram(e, bins=6 * bins, range=(0, 1.05 * e.max()), weights=part)
    return {
        'e': ((at[1:] + at[:-1]) / 2).round(4).tolist(),
        'share': gaussian_filter1d(pull / (at[1] - at[0]), 10).round(6).tolist(),
    }


def _thinned(m, most):
    """Energies and lifetimes of the vibrations for a picture."""
    use = np.flatnonzero((m['e_meV'] > 0.05) & (m['time_ps'] > 0))
    use = use[:: max(1, math.ceil(len(use) / most))]
    return {k: m[k][use].tolist() for k in ('e_meV', 'time_ps', 'cold_ps')}


def at_room(x, way=0):
    return x['ways'][way]['kappa'][x['T'].index(300)]


def _error(way, i):
    """Relative error at temperature number i: of the mesh and of the forces."""
    return math.hypot(way['missed'][i] if way['missed'] else 0, way['noise'] or 0)


def headline(x):
    """What the card of the run says."""
    if x.get('lost'):
        return 'falls out of its shape'
    if 'ways' not in x:
        return ''
    return ', '.join(f'{at_room(x, i):.3g} {w["name"]}'.strip() for i, w in enumerate(x['ways'])) + ' W/(m K)'


def sections(job, r, extra):
    if not r.get('conduct'):
        return []
    x = extra['conduct'] = summary(job, r)
    if 'ways' not in x:
        return []
    I = []
    for i, w in enumerate(x['ways']):
        k = at_room(x, i)
        gain = k / w['simple'][x['T'].index(300)] - 1
        I.append(
            item(
                'Heat conduction at 300 K' + (f', {w["name"]}' if w['name'] else ''),
                k,
                'W/(m K)',
                (
                    f'If every collision stopped the flow it would be {100 * gain:.0f} % less'
                    if gain > 0.005
                    else 'By the vibrations'
                )
                if not i
                else '',
                error=_error(w, x['T'].index(300)) * k,
            )
        )
    for i, w in enumerate(x['ways']):
        I.append(
            item(
                'Half of it travels farther than' + (f', {w["name"]}' if w['name'] else ''),
                w['half'],
                'nm',
                '' if i else 'Grains or films of about this size carry heat much worse than a large crystal',
            )
        )
    if x['zero'] and x['zero'][-1]['cold']:
        top = x['zero'][-1]
        I.append(
            item(
                'Life of the fastest vibration in the cold',
                top['cold'],
                'ps',
                f'{top["e"]:.1f} meV, at zero momentum. At 300 K {top["warm"]:.3g} ps',
            )
        )
    rows = [
        [f'{t}', *[f'{w["kappa"][i]:.4g}' for w in x['ways']], *[f'{w["simple"][i]:.4g}' for w in x['ways']]]
        for i, t in enumerate(x['T'])
    ]
    names = [w['name'] or 'every direction' for w in x['ways']]
    lines = [
        [
            f'{v["e"]:.2f}',
            *(f'{t:.3g}' if t else 'none' for t in (v['cold'], v['warm'])),
            *(f'{HBAR / t:.3g}' if t else '0' for t in (v['cold'], v['warm'])),
        ]
        for v in x['zero']
    ]
    out = [
        {
            'id': 'conduct',
            'title': 'Heat conduction',
            'items': I,
            'table': {'cols': ['T (K)', *names, *[f'simple, {n}' for n in names]], 'rows': rows},
            'folded': 'Every temperature',
            'note': 'In W/(m K), carried by vibrations in a large crystal with the natural mixture of isotopes. "Simple" takes every collision as a stop.',
        }
    ]
    if lines:
        out.append(
            {
                'id': 'widths',
                'title': 'Vibrations at zero momentum',
                'items': [],
                'table': {
                    'cols': [
                        'Energy (meV)',
                        'Life at 0 K (ps)',
                        'Life at 300 K (ps)',
                        'Width at 0 K (meV)',
                        'Width at 300 K (meV)',
                    ],
                    'rows': lines,
                },
                'note': 'The width is the one of the line that light (Raman, infrared) or neutrons see, at half its height, without the resolution of the instrument.',
            }
        )
    return out


def trust(job, r, extra, add):
    x = extra.get('conduct')
    if not x:
        return
    if x.get('lost'):
        add(
            'warn',
            'No stable vibrations',
            f'The slowest vibration has {x["slowest_meV"]:.1f} meV (below zero: the crystal falls out of its shape). Relax the crystal first, or use a larger supercell.',
            {'label': 'Relax it first', 'goal': 'relax', 'params': {'relax_cell': True}},
        )
        return
    if 'ways' not in x:
        return
    if x['rested'] is False:
        add('warn', 'Atoms at rest', 'The atoms had not come to rest when the steps ran out.')
    mesh = ' × '.join(map(str, x['meshes'][-1]))
    if x['ways'][0]['missed'] is None:
        add('warn', 'Mesh of momenta', f'There was time for one mesh only, {mesh}: the error is unknown.')
    else:
        off = max(w['missed'][x['T'].index(300)] for w in x['ways'])
        fine = off < 0.1
        text = f'Up to {mesh} momenta were summed, and the longest waves added from the trend. That leaves an error of about {100 * off:.0f} % at 300 K.'
        if x['known'] is None or x['known'] > x['T'][0]:
            text += (
                f' Below {x["known"]} K it is larger than {100 * ROUGH:.0f} %.'
                if x['known']
                else f' It is larger than {100 * ROUGH:.0f} % at every temperature.'
            )
        add(
            'ok' if fine else 'warn',
            'Mesh of momenta',
            text + ('' if fine else ' More time for the collisions allows a finer mesh.'),
            None
            if fine
            else {'label': 'Allow four hours', 'params': {'options': dict(_options(job), minutes=240)}},
        )
    left = x['fit'][2] / max(x['fit'][1], 1e-12)
    noise = max(w['noise'] or 0 for w in x['ways'])
    if noise:
        add(
            'ok' if noise < 0.05 else 'warn',
            'Enough shaken crystals',
            f'Either half of the {x["snapshots"]} crystals gives the same conductivity within {200 * noise:.1f} %, so all together are good to about {100 * noise:.1f} %.',
            None
            if noise < 0.05
            else {
                'label': f'Shake {2 * x["snapshots"]} crystals',
                'params': {'options': dict(_options(job), snapshots=2 * x['snapshots'])},
            },
        )
    add(
        'ok' if left < 0.25 else 'warn',
        'Forces between three atoms',
        f'Springs leave {1000 * x["fit"][1]:.1f} meV/Å of the forces in the shaken crystals unexplained, and forces between three atoms all but {1000 * x["fit"][2]:.1f} meV/Å.'
        + ('' if left < 0.25 else ' Atoms farther apart may matter, or forces between four atoms.'),
        None
        if left < 0.25
        else {
            'label': 'Reach 1 Å farther',
            'params': {'options': dict(_options(job), reach=round(x['reach'] + 1, 2))},
        },
    )
    if x['failed'] and not x['exact']:
        add(
            'warn',
            'No exact solution',
            'The exact solution came out negative, which cannot be: too few vibrations found partners to collide with. The numbers here count every collision as a stop. A larger supercell or more shaken crystals often help.',
        )
    elif not x['exact']:
        add(
            'info',
            'Every collision counts as a stop',
            'The crystal has too many vibrations for the exact solution. Good conductors come out too low without it.',
        )
    blurred = max(w['blurred'] for w in x['ways'])
    if blurred > BLURRED:
        add(
            'warn',
            'Vibrations that hardly travel',
            f'{100 * blurred:.0f} % of the heat is carried by vibrations that collide before they reach the next atom. There heat also hops from atom to atom, as in glass. That part is missing, so the true value is higher.',
        )
    if r.get('metal'):
        add(
            'warn',
            'Metal: electrons not included',
            'In a metal electrons carry most of the heat, and they also stop vibrations. This is the part of the vibrations alone.',
        )
    if job['params'].get('spin'):
        add(
            'info',
            'Magnetic moments',
            'Ripples in their order carry heat and stop vibrations. Neither is included.',
        )
    add(
        'info',
        'Perfect crystal',
        'Collisions of three vibrations and the natural mixture of isotopes are included. Defects, grain boundaries, and collisions of four vibrations, which count in hot or very good conductors, make real crystals worse.',
    )


def _options(job):
    return job['params'].get('options') or {}


def tables(row, T, extra):
    x = extra.get('conduct')
    if not x or 'ways' not in x:
        return
    names = [w['name'].replace(' ', '_') or 'all' for w in x['ways']]
    T['heat_conduction'] = '\n'.join(
        [','.join(['T_K', *[f'{n}_W_per_mK' for n in names], *[f'simple_{n}_W_per_mK' for n in names]])]
        + [
            row(*v)
            for v in zip(
                x['T'], *[w['kappa'] for w in x['ways']], *[w['simple'] for w in x['ways']], strict=True
            )
        ]
    )
    T['heat_conduction_grains'] = '\n'.join(
        [','.join(['size_nm', *[f'{n}_W_per_mK_at_300K' for n in names]])]
        + [row(*v) for v in zip(x['grains'], *[w['grains'] for w in x['ways']], strict=True)]
    )
    m = x['modes']
    T['lifetimes'] = '\n'.join(
        ['energy_meV,life_300K_ps,life_0K_ps']
        + [row(*v) for v in zip(m['e_meV'], m['time_ps'], m['cold_ps'], strict=True)]
    )
